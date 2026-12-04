"""Tests for mkcomplex: builder, task script (run once in a subprocess) and collector."""

import importlib.util
import os
import resource
import subprocess
import sys
from argparse import Namespace
from pathlib import Path

import pandas as pd
import pytest
from prosapia.core import CollectCtx, ManifestCtx
from prosapia.core.base_collect import by_design
from prosapia.core.executors import PRELUDE_PATH, write_manifest

HERE = Path(__file__).resolve().parent


def _load(name: str):
    spec = importlib.util.spec_from_file_location(name, HERE / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


run_mkcomplex = _load("run_mkcomplex")
collect_mkcomplex = _load("collect_mkcomplex")

COLUMN = "proteinmpnn_sequence"
HEADER = "name\tstatus\tsequence\tchain_lens\tdesign_chain_index\tdesign_copies\n"
FOUR = ("sequence", "chain_lens", "design_chain_index", "design_copies")
DESIGNS = {"d1": "MKV", "d2": "GGSGGW"}


def table(column: str = COLUMN, designs: dict | None = None) -> pd.DataFrame:
    designs = DESIGNS if designs is None else designs
    return pd.DataFrame({column: list(designs.values())}, index=pd.Index(list(designs), name="name"))


def build(df: pd.DataFrame | None = None, input_column: str = COLUMN, **flags):
    args = Namespace(**{
        "input_column": input_column, "force": False, "gpus_per_task": 1,
        "prepend": "", "append": "", "copies": 1, **flags,
    })
    df = table() if df is None else df
    ctx = ManifestCtx(
        source_df=df, target_df=df, args=args, submission_dir=Path("."), leaf="mkcomplex",
        tool_creates_table=False, lookup=lambda *_: None, write_meta=lambda **_: None,
    )
    rows = run_mkcomplex.build_mkcomplex_manifest(ctx)
    assert args.gpus_per_task == 0
    return rows


def _cap_memory():
    resource.setrlimit(resource.RLIMIT_AS, (2**30, 2**30))  # a runaway awk dies instead of eating RAM


def run_script(tmp_path: Path, rows, **env_extra) -> Path:
    """Run mkcomplex.sh once per manifest line, as the local executor does."""
    manifest, out = tmp_path / "manifest.txt", tmp_path / "out"
    out.mkdir(parents=True, exist_ok=True)
    write_manifest(manifest, rows)
    env = {k: v for k, v in os.environ.items() if not k.startswith("SAPIA_")}
    env.update(SAPIA_PRELUDE=str(PRELUDE_PATH), SAPIA_SCHEDULER="local", SAPIA_TOOL_DIR=str(HERE), **env_extra)
    for task_id in range(1, len(rows) + 1):
        proc = subprocess.run(
            ["bash", str(HERE / "mkcomplex.sh"), str(manifest), str(out)],
            env={**env, "SAPIA_TASK_ID": str(task_id)}, cwd=tmp_path,
            capture_output=True, text=True, timeout=10, preexec_fn=_cap_memory,
        )
        assert proc.returncode == 0, proc.stderr
    return out


def collect(df: pd.DataFrame, leaf_dir: Path):
    ctx = CollectCtx(
        df=df, args=Namespace(force=False), table_name="table1", leaf="mkcomplex",
        leaf_dir=leaf_dir, out_dir=leaf_dir, status_col="mkcomplex_status",
        path_col="mkcomplex_path", parent_table=None, parent_df=pd.DataFrame(),
        lookup=lambda *_: None, creates_table=False, default_input_column=COLUMN,
    )
    return by_design(collect_mkcomplex.collect_mkcomplex)(ctx)


def raw(tmp_path: Path, rows, **env_extra) -> dict:
    """Hand-written manifest rows through the script and the collector."""
    out = run_script(tmp_path, rows, **env_extra)
    return collect(table(designs={r[0]: "MKV" for r in rows}), out)


def assemble(tmp_path: Path, df: pd.DataFrame | None = None, **flags) -> dict:
    df = table() if df is None else df
    out = run_script(tmp_path, build(df, **flags))
    return collect(df, out)


def test_prepend_append_order_and_columns(tmp_path):
    got = assemble(tmp_path, prepend="TT,NN", append="VV")["d1"]
    assert got["mkcomplex_status"] == "OK"
    assert got["mkcomplex_sequence"] == "TT/NN/MKV/VV"
    assert got["mkcomplex_chain_lens"] == "2,2,3,2"
    assert got["mkcomplex_design_chain_index"] == 2
    assert got["mkcomplex_design_copies"] == 1


def test_copies_with_fixed_chains_and_alone(tmp_path):
    got = assemble(tmp_path, prepend="TT", append="VV", copies=3)["d2"]
    assert got["mkcomplex_sequence"] == "TT/GGSGGW/GGSGGW/GGSGGW/VV"
    assert got["mkcomplex_chain_lens"] == "2,6,6,6,2"
    assert got["mkcomplex_design_chain_index"] == 1
    assert got["mkcomplex_design_copies"] == 3

    (tmp_path / "b").mkdir()
    alone = assemble(tmp_path / "b", copies=2)
    assert alone["d1"]["mkcomplex_sequence"] == "MKV/MKV"
    assert alone["d1"]["mkcomplex_chain_lens"] == "3,3"
    assert alone["d1"]["mkcomplex_design_chain_index"] == 0
    assert alone["d1"]["mkcomplex_design_copies"] == 2


def test_prepend_with_three_copies(tmp_path):
    got = assemble(tmp_path, prepend="TT", copies=3)["d1"]
    assert got["mkcomplex_sequence"] == "TT/MKV/MKV/MKV"
    assert got["mkcomplex_chain_lens"] == "2,3,3,3"
    assert (got["mkcomplex_design_chain_index"], got["mkcomplex_design_copies"]) == (1, 3)


def test_manifest_row_and_single_prepend(tmp_path):
    rows = build(prepend="TT", append="")
    assert rows[0] == ("d1", "MKV", "TT", "", "1")
    assert assemble(tmp_path, prepend="TT")["d2"]["mkcomplex_sequence"] == "TT/GGSGGW"


def test_chain_cap(tmp_path):
    assert len(build(prepend=",".join(["T"] * 25))) == 2  # 25 + 1 design = 26
    with pytest.raises(ValueError, match="27 chains"):
        build(prepend=",".join(["T"] * 26))
    with pytest.raises(ValueError, match="at most 26"):
        build(prepend="T", copies=26)


@pytest.mark.parametrize("flag", ["prepend", "append"])
@pytest.mark.parametrize("bad", ["TTX", "ttt", "TT,,VV", "TT,", "T T", "TB"])
def test_bad_fixed_chain_is_a_submit_error(flag, bad):
    with pytest.raises(ValueError, match=f"--{flag}"):
        build(**{flag: bad})


def test_bad_design_sequence_is_an_error_row_with_na(tmp_path):
    df = table(designs={"ok": "MKV", "x": "MKXV", "multi": "MKV/MKV", "lower": "mkv"})
    got = assemble(tmp_path, df, prepend="TT")
    assert got["ok"]["mkcomplex_status"] == "OK"
    for name in ("x", "multi", "lower"):
        row = got[name]
        assert row["mkcomplex_status"].startswith("error: invalid design sequence"), name
        assert all(row[f"mkcomplex_{c}"] is None for c in FOUR), name


def test_append_only_and_whitespace_handling(tmp_path):
    got = assemble(tmp_path, table(designs={"a": " MKV ", "b": "MKV"}), append="VV")["a"]
    assert got["mkcomplex_sequence"] == "MKV/VV"
    assert got["mkcomplex_chain_lens"] == "3,2"
    assert got["mkcomplex_design_chain_index"] == 0
    assert got["mkcomplex_design_copies"] == 1
    assert assemble(tmp_path / "s", prepend="T, T ,\tT")["d1"]["mkcomplex_sequence"] == "T/T/T/MKV"


@pytest.mark.parametrize("cell", ["   ", "MK V", "MK\u00a0V"])
def test_blank_or_interior_space_design_is_an_error_row(tmp_path, cell):
    got = assemble(tmp_path, table(designs={"d1": cell}), prepend="TT")["d1"]
    assert got["mkcomplex_status"].startswith("error: invalid design sequence")
    assert got["mkcomplex_sequence"] is None


@pytest.mark.parametrize("cell", ["MKV\n", "MKV\t", "MKV\r\n", "\tMKV \n"])
def test_trailing_control_characters_are_stripped_not_refused(cell):
    assert [r[1] for r in build(table(designs={"d1": cell}), prepend="TT")] == ["MKV"]


@pytest.mark.parametrize("char", ["\t", "\n", "\r"])
def test_design_cell_with_tab_or_newline_is_a_submit_error(char):
    with pytest.raises(ValueError, match=r"design 'd1'.*tab, newline or carriage return"):
        build(table(designs={"d1": f"MK{char}V", "d2": "MKV"}), prepend="TT")


@pytest.mark.parametrize(
    "row",
    [
        ("d1", "MKV", "TT", "", "VV"),  # non-numeric copies
        ("d1", "MKV", "TT", "", ""),  # empty copies
        ("d1", "MKV", "TT", "", "0"),
        ("d1", "MKV", "TT", "", "999999999"),
        ("d1", "MK\tV", "TT", "", "1"),  # a tab inside a cell shifts the fields
        ("d1", "MKV", "TT"),  # truncated line
        ("d1", "MKV", "TT", "", "1", ""),  # a trailing empty field
        ("d1", "MKV", "TT", "", "27"),  # above the 26-chain cap
        ("d1", "MKV", "TT", "", "100"),
        ("d1", "MKV", "TT", "", "012"),  # the builder never emits a leading zero; busybox awk reads it as octal
    ],
)
def test_malformed_manifest_line_is_an_error_row_not_a_hang(tmp_path, row):
    got = raw(tmp_path, [row])["d1"]
    assert got["mkcomplex_status"] == "error: malformed manifest line"
    assert all(got[f"mkcomplex_{c}"] is None for c in FOUR)


def test_copies_at_the_cap(tmp_path):
    got = raw(tmp_path, [("d1", "MKV", "", "", "26")])["d1"]
    assert got["mkcomplex_design_copies"] == 26
    assert got["mkcomplex_chain_lens"] == ",".join(["3"] * 26)


def test_non_ascii_design_straddling_byte_40_does_not_break_collect(tmp_path):
    cell = "M" * 39 + "\u00e9" * 3
    for i, loc in enumerate(("C", "C.UTF-8")):  # bytewise and char-wise substr
        got = raw(tmp_path / str(i), [("d1", cell, "TT", "", "1")], LC_ALL=loc)["d1"]
        assert got["mkcomplex_status"].startswith("error: invalid design sequence"), loc
        assert got["mkcomplex_sequence"] is None


def test_refusals():
    with pytest.raises(ValueError, match="nothing to assemble"):
        build()
    with pytest.raises(ValueError, match="--copies must be >= 1"):
        build(prepend="TT", copies=0)
    with pytest.raises(ValueError, match="--copies must be >= 1"):
        build(copies=-1)


def test_missing_input_column_names_it_and_lists_sequence_columns():
    df = table("atomium_sequence").assign(boltz_plddt=1.0, rfd3_seq_hash="x", n_res=3)
    with pytest.raises(ValueError) as err:
        build(df, prepend="TT")
    msg = str(err.value)
    assert COLUMN in msg and "atomium_sequence" in msg and "rfd3_seq_hash" in msg
    assert "boltz_plddt" not in msg
    rows = build(df, input_column="atomium_sequence", prepend="TT")
    assert [r[1] for r in rows] == ["MKV", "GGSGGW"]


def test_already_ok_rows_are_not_resubmitted():
    df = table().assign(mkcomplex_status=["OK", "error: x"])
    assert [r[0] for r in build(df, prepend="TT")] == ["d2"]


def test_no_tsv_anywhere_is_marked_missing_by_the_framework(tmp_path):
    leaf = tmp_path / "mkcomplex"
    (leaf / ".submissions" / "00").mkdir(parents=True)
    got = collect(table(), leaf)
    assert got == {"d1": {"mkcomplex_status": "missing"}, "d2": {"mkcomplex_status": "missing"}}


SUB = {"00": "AA", "01": "BB"}


def _two_submissions(tmp_path: Path) -> Path:
    """Submission 00 ran d1 and d2; submission 01 re-ran both but d1's task was killed."""
    leaf = tmp_path / "mkcomplex"
    for sub, name in (("00", "d1"), ("00", "d2"), ("01", "d2")):
        out = leaf / ".submissions" / sub
        out.mkdir(parents=True, exist_ok=True)
        (out / f"{name}.tsv").write_text(
            HEADER + f"{name}\tOK\tTT/{SUB[sub]}\t2,2\t1\t1\n"
        )
    return leaf


def test_newest_submission_answers_when_it_has_a_tsv(tmp_path):
    got = collect(table(), _two_submissions(tmp_path))
    assert got["d2"]["mkcomplex_sequence"] == "TT/BB"
    assert got["d2"]["mkcomplex_design_chain_index"] == 1


@pytest.mark.xfail(
    strict=True,
    reason="by_design treats 'no TSV' as 'not in this submission' and falls through to the "
    "older submission, so a killed task of a re-run returns the older result, not 'missing'.",
)
def test_killed_task_in_newest_submission_is_missing_not_the_older_result(tmp_path):
    got = collect(table(), _two_submissions(tmp_path))
    assert got["d1"] == {"mkcomplex_status": "missing"}


def test_header_only_and_empty_tsv_are_error_rows(tmp_path):
    leaf = tmp_path / "mkcomplex"
    (leaf / ".submissions" / "00").mkdir(parents=True)
    (leaf / ".submissions" / "00" / "d1.tsv").write_text(HEADER)
    (leaf / ".submissions" / "00" / "d2.tsv").write_text("")
    got = collect(table(), leaf)
    assert got["d1"]["mkcomplex_status"] == "error: empty tsv"
    assert got["d2"]["mkcomplex_status"] == "error: empty tsv"



def collect_tsv(tmp_path: Path, text: str) -> dict:
    leaf = tmp_path / "mkcomplex"
    (leaf / ".submissions" / "00").mkdir(parents=True)
    (leaf / ".submissions" / "00" / "d1.tsv").write_bytes(text.encode() if isinstance(text, str) else text)
    return collect(table(designs={"d1": "MKV"}), leaf)["d1"]


def test_empty_tsv_clears_all_columns(tmp_path):
    got = collect_tsv(tmp_path, HEADER)
    assert got["mkcomplex_status"] == "error: empty tsv"
    assert all(got[f"mkcomplex_{c}"] is None for c in FOUR)


@pytest.mark.parametrize(
    "body",
    [
        "d1\tOK\t\t3,3\t0\t1\n",  # blank sequence
        "d1\tOK\tMKV/MKV\t\t0\t1\n",  # blank chain_lens
        "d1\tOK\tMKV/MKV\t3,3\t\t1\n",  # blank index
        "d1\tOK\tMKV/MKV\t3,3\t0\t\n",  # blank design_copies
        "d1\tOK\tMKV/MKV\t3\t0\t1\n",  # chain count mismatch
        "d1\tOK\tMKV/MKV\t3,3\t1.0\t1\n",  # index not a plain integer
        "d1\tOK\tMKV/MKV\t3,3\t-1\t1\n",
        "d1\tOK\tMKV/MKV\t3,3\t2\t1\n",  # index beyond the chains
        "d1\tOK\tMKV/MKV\t3,3\t0\t0\n",  # copies < 1
        "d1\tOK\tMKV/MKV\t3,3\t0\t1.0\n",  # copies not a plain integer
        "d1\tOK\tMKV/MKV\t3,3\t0\t-1\n",
        "d1\tOK\tMKV/MKV\t3,3\t0\tx\n",
        "d1\tOK\tMKV/MKV\t3,3\t1\t2\n",  # design chains run past the last chain
        "d1\tOK\tMKV/MKV\t3,3\t0\t3\n",
        "d1\tOK\tMKV/MKV\t9,x\t0\t1\n",  # chain_lens not integers
        "d1\tOK\tMKV/MKV\t3,4\t0\t1\n",  # lengths disagree with the sequence
        "d1\tOK\tTT//MKV\t2,0,3\t1\t1\n",  # empty chain
        "d1\tOK\tMK\ufffd/MKV\t3,3\t0\t1\n",  # replacement character
        "d1\tOK\tMKV/mkv\t3,3\t0\t1\n",
    ],
)
def test_inconsistent_ok_row_is_an_error_row(tmp_path, body):
    got = collect_tsv(tmp_path, HEADER + body)
    assert got["mkcomplex_status"] == "error: inconsistent tsv"
    assert all(got[f"mkcomplex_{c}"] is None for c in FOUR)


def test_tsv_cut_before_its_final_newline_is_inconsistent(tmp_path):
    got = collect_tsv(tmp_path, HEADER + "d1\tOK\tMKV/MKV\t3,3\t0\t1")  # copies '12' cut to '1'
    assert got["mkcomplex_status"] == "error: inconsistent tsv"
    assert all(got[f"mkcomplex_{c}"] is None for c in FOUR)


def test_invalid_bytes_inside_the_sequence_are_inconsistent(tmp_path):
    got = collect_tsv(tmp_path, (HEADER + "d1\tOK\tMK\xffV/MKV\t3,3\t0\t1\n").encode("latin-1"))
    assert got["mkcomplex_status"] == "error: inconsistent tsv"


def test_crlf_tsv_collects(tmp_path):
    text = (HEADER + "d1\tOK\tTT/MKV\t2,3\t1\t1\n").replace("\n", "\r\n")
    assert collect_tsv(tmp_path, text) == {
        "mkcomplex_status": "OK", "mkcomplex_sequence": "TT/MKV", "mkcomplex_chain_lens": "2,3",
        "mkcomplex_design_chain_index": 1, "mkcomplex_design_copies": 1,
    }


@pytest.mark.parametrize("body", ["d1\tOK\tMKV/MKV\t3,3\t0\t1\textra\n", "d1\tOK\tMKV\n"])
def test_wrong_field_count_is_an_error_row_not_an_abort(tmp_path, body):
    got = collect_tsv(tmp_path, HEADER + body)
    assert got["mkcomplex_status"].startswith("error: ")
    assert got["mkcomplex_sequence"] is None


def test_unicode_line_separator_in_an_error_message_does_not_split_the_row(tmp_path):
    got = collect_tsv(tmp_path, HEADER + "d1\terror: bad \u2028 x\t\t\t\t\n")
    assert got["mkcomplex_status"] == "error: bad \u2028 x"


def test_blank_status_is_an_explicit_error(tmp_path):
    got = collect_tsv(tmp_path, HEADER + "d1\t\tMKV/MKV\t3,3\t0\t1\n")
    assert got["mkcomplex_status"].startswith("error: ") and "nan" not in got["mkcomplex_status"]
    assert got["mkcomplex_sequence"] is None


def test_old_eight_column_tsv_still_collects(tmp_path):
    old = (
        "name\tstatus\tsequence\tn_chains\tchain_lens\tdesign_chain_index\ttotal_len\tdesign_copies\n"
        "d1\tOK\tTT/MKV\t2\t2,3\t1\t5\t1\n"
    )
    got = collect_tsv(tmp_path, old)
    assert got == {
        "mkcomplex_status": "OK", "mkcomplex_sequence": "TT/MKV",
        "mkcomplex_chain_lens": "2,3", "mkcomplex_design_chain_index": 1, "mkcomplex_design_copies": 1,
    }


def test_invalid_utf8_in_a_tsv_does_not_abort_collect(tmp_path):
    bad = (HEADER + "d1\terror: bad: M\xc3\t\t\t\t\n").encode("latin-1")
    got = collect_tsv(tmp_path, bad)
    assert got["mkcomplex_status"].startswith("error: bad")
