"""Tests for seqjoin: builder, task script (run once in a subprocess) and collector."""

import importlib.util
import os
import resource
import tempfile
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
    module = importlib.util.module_from_spec(spec)  # type: ignore[arg-type]
    sys.modules[name] = module
    spec.loader.exec_module(module)  # type: ignore[union-attr]
    return module


run_seqjoin = _load("run_seqjoin")
collect_seqjoin = _load("collect_seqjoin")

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
        "prepend": "", "append": "", "copies": 1, "designs_per_task": 500, **flags,
    })
    df = table() if df is None else df
    ctx = ManifestCtx(
        source_df=df, target_df=df, args=args, submission_dir=Path(tempfile.mkdtemp()),  # type: ignore[arg-type]
        leaf="seqjoin", tool_creates_table=False, lookup=lambda *_: None,
        write_meta=lambda **_: None,
    )
    rows = run_seqjoin.build_seqjoin_manifest(ctx)
    assert args.gpus_per_task == 0
    return rows


def shards(rows) -> list[list[tuple[str, ...]]]:
    """The (name, sequence) pairs each manifest row's sub-manifest holds."""
    return [
        [tuple(ln.split("\t")) for ln in Path(r[0]).read_text().splitlines()] for r in rows
    ]


def members(rows) -> list[tuple[str, ...]]:
    return [m for shard in shards(rows) for m in shard]


def _cap_memory():
    resource.setrlimit(resource.RLIMIT_AS, (2**30, 2**30))  # a runaway awk dies instead of eating RAM


def run_script(tmp_path: Path, rows, **env_extra) -> Path:
    """Run seqjoin.sh once per manifest line, as the local executor does."""
    manifest, out = tmp_path / "manifest.txt", tmp_path / "out"
    out.mkdir(parents=True, exist_ok=True)
    write_manifest(manifest, rows)
    env = {k: v for k, v in os.environ.items() if not k.startswith("SAPIA_")}
    # The prelude's sapia_activate_workspace needs the submit interpreter under SAPIA_SCHEDULER=local.
    env.update(SAPIA_PRELUDE=str(PRELUDE_PATH), SAPIA_SCHEDULER="local", SAPIA_TOOL_DIR=str(HERE),
               SAPIA_PYTHON=sys.executable, **env_extra)
    for task_id in range(1, len(rows) + 1):
        proc = subprocess.run(
            ["bash", str(HERE / "seqjoin.sh"), str(manifest), str(out)],
            env={**env, "SAPIA_TASK_ID": str(task_id)}, cwd=tmp_path,
            capture_output=True, text=True, timeout=10, preexec_fn=_cap_memory,
        )
        assert proc.returncode == 0, proc.stderr
    return out


def collect(df: pd.DataFrame, leaf_dir: Path):
    ctx = CollectCtx(
        df=df, args=Namespace(force=False), table_name="table1", leaf="seqjoin",  # type: ignore[arg-type]
        leaf_dir=leaf_dir, out_dir=leaf_dir, status_col="seqjoin_status",
        path_col="seqjoin_path", parent_table=None, parent_df=pd.DataFrame(),
        lookup=lambda *_: None, creates_table=False, default_input_column=COLUMN,
    )
    return by_design(collect_seqjoin.collect_seqjoin)(ctx)


def raw(tmp_path: Path, lines, prepend="TT", append="", copies="1", **env_extra) -> dict:
    """A hand-written sub-manifest and flag tail through the script and the collector."""
    tmp_path.mkdir(parents=True, exist_ok=True)
    task_file = tmp_path / "task_0.tsv"
    task_file.write_text("".join("\t".join(m) + "\n" for m in lines))
    out = run_script(tmp_path, [(str(task_file), prepend, append, copies)], **env_extra)
    return collect(table(designs={m[0]: "MKV" for m in lines}), out)


def assemble(tmp_path: Path, df: pd.DataFrame | None = None, **flags) -> dict:
    df = table() if df is None else df
    out = run_script(tmp_path, build(df, **flags))
    return collect(df, out)


def test_prepend_append_order_and_columns(tmp_path):
    got = assemble(tmp_path, prepend="TT,NN", append="VV")["d1"]
    assert got["seqjoin_status"] == "OK"
    assert got["seqjoin_sequence"] == "TT/NN/MKV/VV"
    assert got["seqjoin_chain_lens"] == "2,2,3,2"
    assert got["seqjoin_design_chain_index"] == 2
    assert got["seqjoin_design_copies"] == 1


def test_copies_with_fixed_chains_and_alone(tmp_path):
    got = assemble(tmp_path, prepend="TT", append="VV", copies=3)["d2"]
    assert got["seqjoin_sequence"] == "TT/GGSGGW/GGSGGW/GGSGGW/VV"
    assert got["seqjoin_chain_lens"] == "2,6,6,6,2"
    assert got["seqjoin_design_chain_index"] == 1
    assert got["seqjoin_design_copies"] == 3

    (tmp_path / "b").mkdir()
    alone = assemble(tmp_path / "b", copies=2)
    assert alone["d1"]["seqjoin_sequence"] == "MKV/MKV"
    assert alone["d1"]["seqjoin_chain_lens"] == "3,3"
    assert alone["d1"]["seqjoin_design_chain_index"] == 0
    assert alone["d1"]["seqjoin_design_copies"] == 2


def test_prepend_with_three_copies(tmp_path):
    got = assemble(tmp_path, prepend="TT", copies=3)["d1"]
    assert got["seqjoin_sequence"] == "TT/MKV/MKV/MKV"
    assert got["seqjoin_chain_lens"] == "2,3,3,3"
    assert (got["seqjoin_design_chain_index"], got["seqjoin_design_copies"]) == (1, 3)


def test_manifest_row_and_single_prepend(tmp_path):
    rows = build(prepend="TT", append="")
    assert len(rows) == 1 and rows[0][1:] == ("TT", "", "1")
    assert members(rows) == [("d1", "MKV"), ("d2", "GGSGGW")]
    assert assemble(tmp_path, prepend="TT")["d2"]["seqjoin_sequence"] == "TT/GGSGGW"


def test_designs_per_task_splits_the_batch(tmp_path):
    df = table(designs={f"d{i}": "MKV" for i in range(5)})
    rows = build(df, prepend="TT", designs_per_task=2)
    assert [len(shard) for shard in shards(rows)] == [2, 2, 1]
    got = collect(df, run_script(tmp_path, rows))
    assert all(got[name]["seqjoin_sequence"] == "TT/MKV" for name in df.index)


def test_one_bad_design_does_not_abort_the_rest_of_its_shard(tmp_path):
    got = raw(tmp_path, [("a", "MKV"), ("b", "MKXV"), ("c", "GGS")])
    assert got["a"]["seqjoin_status"] == "OK" and got["c"]["seqjoin_status"] == "OK"
    assert got["b"]["seqjoin_status"].startswith("error: invalid design sequence")


def test_chain_cap(tmp_path):
    assert len(members(build(prepend=",".join(["T"] * 25)))) == 2  # 25 + 1 design = 26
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
    assert got["ok"]["seqjoin_status"] == "OK"
    for name in ("x", "multi", "lower"):
        row = got[name]
        assert row["seqjoin_status"].startswith("error: invalid design sequence"), name
        assert all(row[f"seqjoin_{c}"] is None for c in FOUR), name


def test_append_only_and_whitespace_handling(tmp_path):
    got = assemble(tmp_path, table(designs={"a": " MKV ", "b": "MKV"}), append="VV")["a"]
    assert got["seqjoin_sequence"] == "MKV/VV"
    assert got["seqjoin_chain_lens"] == "3,2"
    assert got["seqjoin_design_chain_index"] == 0
    assert got["seqjoin_design_copies"] == 1
    assert assemble(tmp_path / "s", prepend="T, T ,\tT")["d1"]["seqjoin_sequence"] == "T/T/T/MKV"


@pytest.mark.parametrize("cell", ["   ", "MK V", "MK\u00a0V"])
def test_blank_or_interior_space_design_is_an_error_row(tmp_path, cell):
    got = assemble(tmp_path, table(designs={"d1": cell}), prepend="TT")["d1"]
    assert got["seqjoin_status"].startswith("error: invalid design sequence")
    assert got["seqjoin_sequence"] is None


@pytest.mark.parametrize("cell", ["MKV\n", "MKV\t", "MKV\r\n", "\tMKV \n"])
def test_trailing_control_characters_are_stripped_not_refused(cell):
    assert [m[1] for m in members(build(table(designs={"d1": cell}), prepend="TT"))] == ["MKV"]


@pytest.mark.parametrize("char", ["\t", "\n", "\r"])
def test_design_cell_with_tab_or_newline_is_a_submit_error(char):
    with pytest.raises(ValueError, match=r"design 'd1'.*tab, newline or carriage return"):
        build(table(designs={"d1": f"MK{char}V", "d2": "MKV"}), prepend="TT")


@pytest.mark.parametrize(
    "lines, copies",
    [
        ([("d1", "MKV")], "VV"),  # non-numeric copies
        ([("d1", "MKV")], ""),  # empty copies (a truncated manifest row cuts to this)
        ([("d1", "MKV")], "0"),
        ([("d1", "MKV")], "999999999"),
        ([("d1", "MKV")], "27"),  # above the 26-chain cap
        ([("d1", "MKV")], "100"),
        ([("d1", "MKV")], "012"),  # the builder never emits a leading zero; busybox awk reads it as octal
        ([("d1", "MK\tV")], "1"),  # a tab inside a cell shifts the fields
        ([("d1",)], "1"),  # truncated sub-manifest line
        ([("d1", "MKV", "")], "1"),  # a trailing empty field
    ],
)
def test_malformed_manifest_line_is_an_error_row_not_a_hang(tmp_path, lines, copies):
    got = raw(tmp_path, lines, copies=copies)["d1"]
    assert got["seqjoin_status"] == "error: malformed manifest line"
    assert all(got[f"seqjoin_{c}"] is None for c in FOUR)


def test_copies_at_the_cap(tmp_path):
    got = raw(tmp_path, [("d1", "MKV")], prepend="", copies="26")["d1"]
    assert got["seqjoin_design_copies"] == 26
    assert got["seqjoin_chain_lens"] == ",".join(["3"] * 26)


def test_non_ascii_design_straddling_byte_40_does_not_break_collect(tmp_path):
    cell = "M" * 39 + "\u00e9" * 3
    for i, loc in enumerate(("C", "C.UTF-8")):  # bytewise and char-wise substr
        got = raw(tmp_path / str(i), [("d1", cell)], LC_ALL=loc)["d1"]
        assert got["seqjoin_status"].startswith("error: invalid design sequence"), loc
        assert got["seqjoin_sequence"] is None


def test_refusals():
    with pytest.raises(ValueError, match="nothing to assemble"):
        build()
    with pytest.raises(ValueError, match="--copies must be >= 1"):
        build(prepend="TT", copies=0)
    with pytest.raises(ValueError, match="--copies must be >= 1"):
        build(copies=-1)
    with pytest.raises(ValueError, match="--designs-per-task must be >= 1"):
        build(prepend="TT", designs_per_task=0)


def test_missing_input_column_names_it_and_lists_sequence_columns():
    df = table("atomium_sequence").assign(boltz_plddt=1.0, rfd3_seq_hash="x", n_res=3)
    with pytest.raises(ValueError) as err:
        build(df, prepend="TT")
    msg = str(err.value)
    assert COLUMN in msg and "atomium_sequence" in msg and "rfd3_seq_hash" in msg
    assert "boltz_plddt" not in msg
    rows = build(df, input_column="atomium_sequence", prepend="TT")
    assert [m[1] for m in members(rows)] == ["MKV", "GGSGGW"]


def test_already_ok_rows_are_not_resubmitted():
    df = table().assign(seqjoin_status=["OK", "error: x"])
    assert [m[0] for m in members(build(df, prepend="TT"))] == ["d2"]


def test_no_tsv_anywhere_is_marked_missing_by_the_framework(tmp_path):
    leaf = tmp_path / "seqjoin"
    (leaf / ".submissions" / "00").mkdir(parents=True)
    got = collect(table(), leaf)
    assert got == {"d1": {"seqjoin_status": "missing"}, "d2": {"seqjoin_status": "missing"}}


SUB = {"00": "AA", "01": "BB"}


def _two_submissions(tmp_path: Path) -> Path:
    """Submission 00 ran d1 and d2; submission 01 re-ran both but d1's task was killed."""
    leaf = tmp_path / "seqjoin"
    for sub, name in (("00", "d1"), ("00", "d2"), ("01", "d2")):
        out = leaf / ".submissions" / sub
        out.mkdir(parents=True, exist_ok=True)
        (out / f"{name}.tsv").write_text(
            HEADER + f"{name}\tOK\tTT/{SUB[sub]}\t2,2\t1\t1\n"
        )
    return leaf


def test_newest_submission_answers_when_it_has_a_tsv(tmp_path):
    got = collect(table(), _two_submissions(tmp_path))
    assert got["d2"]["seqjoin_sequence"] == "TT/BB"
    assert got["d2"]["seqjoin_design_chain_index"] == 1


@pytest.mark.xfail(
    strict=True,
    reason="by_design treats 'no TSV' as 'not in this submission' and falls through to the "
    "older submission, so a killed task of a re-run returns the older result, not 'missing'.",
)
def test_killed_task_in_newest_submission_is_missing_not_the_older_result(tmp_path):
    got = collect(table(), _two_submissions(tmp_path))
    assert got["d1"] == {"seqjoin_status": "missing"}


def test_header_only_and_empty_tsv_are_error_rows(tmp_path):
    leaf = tmp_path / "seqjoin"
    (leaf / ".submissions" / "00").mkdir(parents=True)
    (leaf / ".submissions" / "00" / "d1.tsv").write_text(HEADER)
    (leaf / ".submissions" / "00" / "d2.tsv").write_text("")
    got = collect(table(), leaf)
    assert got["d1"]["seqjoin_status"] == "error: empty tsv"
    assert got["d2"]["seqjoin_status"] == "error: empty tsv"



def collect_tsv(tmp_path: Path, text: str | bytes) -> dict:
    leaf = tmp_path / "seqjoin"
    (leaf / ".submissions" / "00").mkdir(parents=True)
    (leaf / ".submissions" / "00" / "d1.tsv").write_bytes(text.encode() if isinstance(text, str) else text)
    return collect(table(designs={"d1": "MKV"}), leaf)["d1"]


def test_empty_tsv_clears_all_columns(tmp_path):
    got = collect_tsv(tmp_path, HEADER)
    assert got["seqjoin_status"] == "error: empty tsv"
    assert all(got[f"seqjoin_{c}"] is None for c in FOUR)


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
    assert got["seqjoin_status"] == "error: inconsistent tsv"
    assert all(got[f"seqjoin_{c}"] is None for c in FOUR)


def test_tsv_cut_before_its_final_newline_is_inconsistent(tmp_path):
    got = collect_tsv(tmp_path, HEADER + "d1\tOK\tMKV/MKV\t3,3\t0\t1")  # copies '12' cut to '1'
    assert got["seqjoin_status"] == "error: inconsistent tsv"
    assert all(got[f"seqjoin_{c}"] is None for c in FOUR)


def test_invalid_bytes_inside_the_sequence_are_inconsistent(tmp_path):
    got = collect_tsv(tmp_path, (HEADER + "d1\tOK\tMK\xffV/MKV\t3,3\t0\t1\n").encode("latin-1"))
    assert got["seqjoin_status"] == "error: inconsistent tsv"


def test_crlf_tsv_collects(tmp_path):
    text = (HEADER + "d1\tOK\tTT/MKV\t2,3\t1\t1\n").replace("\n", "\r\n")
    assert collect_tsv(tmp_path, text) == {
        "seqjoin_status": "OK", "seqjoin_sequence": "TT/MKV", "seqjoin_chain_lens": "2,3",
        "seqjoin_design_chain_index": 1, "seqjoin_design_copies": 1,
    }


@pytest.mark.parametrize("body", ["d1\tOK\tMKV/MKV\t3,3\t0\t1\textra\n", "d1\tOK\tMKV\n"])
def test_wrong_field_count_is_an_error_row_not_an_abort(tmp_path, body):
    got = collect_tsv(tmp_path, HEADER + body)
    assert got["seqjoin_status"].startswith("error: ")
    assert got["seqjoin_sequence"] is None


def test_unicode_line_separator_in_an_error_message_does_not_split_the_row(tmp_path):
    got = collect_tsv(tmp_path, HEADER + "d1\terror: bad \u2028 x\t\t\t\t\n")
    assert got["seqjoin_status"] == "error: bad \u2028 x"


def test_blank_status_is_an_explicit_error(tmp_path):
    got = collect_tsv(tmp_path, HEADER + "d1\t\tMKV/MKV\t3,3\t0\t1\n")
    assert got["seqjoin_status"].startswith("error: ") and "nan" not in got["seqjoin_status"]
    assert got["seqjoin_sequence"] is None


def test_old_eight_column_tsv_still_collects(tmp_path):
    old = (
        "name\tstatus\tsequence\tn_chains\tchain_lens\tdesign_chain_index\ttotal_len\tdesign_copies\n"
        "d1\tOK\tTT/MKV\t2\t2,3\t1\t5\t1\n"
    )
    got = collect_tsv(tmp_path, old)
    assert got == {
        "seqjoin_status": "OK", "seqjoin_sequence": "TT/MKV",
        "seqjoin_chain_lens": "2,3", "seqjoin_design_chain_index": 1, "seqjoin_design_copies": 1,
    }


def test_invalid_utf8_in_a_tsv_does_not_abort_collect(tmp_path):
    bad = (HEADER + "d1\terror: bad: M\xc3\t\t\t\t\n").encode("latin-1")
    got = collect_tsv(tmp_path, bad)
    assert got["seqjoin_status"].startswith("error: bad")
