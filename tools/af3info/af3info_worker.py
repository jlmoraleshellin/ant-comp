#!/usr/bin/env python3
"""
Per-task step of af3info: extra numbers from the files an alphafold3 leaf already wrote
beside <prefix>_model.cif (nothing is re-predicted). Flags, columns and traps:
``.claude/skills/af3info/SKILL.md``; run ``sapia run af3info`` rather than this.

Blocks: core (always), binder (--binder-chains and --target-chains), designed region
(--designed-chain and --designed-prefix), free regions (--region-chain and --region-names,
spans resolved by the builder). A row is an ERROR ROW, never a default or a
trimmed fit, when the premise fails in any requested block: one token per residue, the
token/atom/chain maps of AF3's JSONs agreeing with the CIF, finite values, protein named
chains. The summary JSON is read only for the binder block.

Optional --low-plddt CUTOFF adds ONE column, n_low_plddt: the number of protein residues of the
whole file (all chains) whose pLDDT is STRICTLY below CUTOFF; --low-plddt-trim N ignores the first
and last N protein residues of EACH chain in that count only (every other column keeps all
residues). Per-residue pLDDT is the one plddt_mean / plddt_min use: the MEAN of
atom_plddts (confidences JSON) over ALL atom records of that residue, as the file writes them
(not the CA atom's value). The cutoff is echoed
in the raw TSV as low_plddt_cutoff, the trim as low_plddt_trim (not collected columns).
"""

import argparse
import csv
import json
import sys
from pathlib import Path

import gemmi
import numpy as np

# Max atom_plddts vs B-factor gap (measured identical; boltzconf's tolerance).
PLDDT_BFAC_TOL = 0.05

# Rounding allowance (A) for chain_pair_pae_min vs its recomputation from pae.
CHAIN_PAE_MIN_TOL = 0.1

# Bare metric names in write order, per block; names shared with boltzconf are identical.
CORE_TRUST = ["n_tokens", "n_res_struct", "chains", "plddt_bfac_maxdiff", "stem_matches_name", "input_source"]
CORE_SCIENCE = ["plddt_mean", "plddt_min"]
BINDER_TRUST = [
    "binder_n_res",
    "n_target_res",
    "chain_pae_min_maxdiff",
    "chain_pae_min_margin",
    "binder_seq_match",
]
BINDER_SCIENCE = [
    "binder_plddt",
    "binder_plddt_min",
    "chains_ptm_binder",
    "iptm_binder_mean",
    "iptm_binder_max",
    "iptm_binder_top2",
    # ipSAE, binder level: over binder-vs-target pairs, from the per-pair max direction.
    "ipsae_binder_mean",
    "ipsae_binder_max",
    "ipsae_binder_top2",
    "ipsae_pae_cutoff",
]
DESIGNED_TRUST = ["designed_n_res"]
DESIGNED_SCIENCE = ["designed_plddt", "designed_plddt_min"]
# Per region <name>: <name>_n_res (trust), then <name>_plddt and <name>_plddt_min.
# With --low-plddt: n_low_plddt follows the core pLDDT columns; the echoes low_plddt_cutoff and
# low_plddt_trim (raw TSV only, never collected) come last.
LOW_CUTOFF_COLUMN = "low_plddt_cutoff"
LOW_TRIM_COLUMN = "low_plddt_trim"

# One-letter codes; anything else reads 'X', so it can only make the comparison fail.
THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V",
}

# Per target chain, the ipSAE block -- boltzconf's templates, unchanged.
IPSAE_PER_CHAIN_TEMPLATES = [
    "ipsae_binder_to_{k}",       # frame on the binder, chain k scored
    "ipsae_{k}_to_binder",       # frame on chain k, binder scored
    "ipsae_max_{k}",             # the reference's "max" row for this pair
    "ipsae_n0res_binder_to_{k}",  # support of ipsae_binder_to_{k}
    "ipsae_n0res_{k}_to_binder",  # support of ipsae_{k}_to_binder
    "ipsae_d0res_max_{k}",       # d0 of whichever direction won ipsae_max_{k}
    "ipsae_nres_binder_{k}",     # binder residues with any sub-cutoff PAE to k
    "ipsae_nres_{k}",            # chain-k residues reached from the binder
]
# ipsae_min_{k} and ipsae_binder_min are derived by the collector, not written here.


class Args(argparse.Namespace):
    task_file: Path
    binder_chains: str
    target_chains: str
    ipsae_pae_cutoff: float | None
    low_plddt: float | None
    low_plddt_trim: int | None
    input_column: str
    sequence_column: str
    designed_chain: str
    designed_prefix: str
    region_chain: str
    region_names: str
    out_dir: Path


class StructureError(ValueError):
    """The file was read but holds nothing usable, or could not be parsed."""


def split_list(value: str) -> list[str]:
    return [tok.strip() for tok in value.split(",") if tok.strip()]


def chain_key(chain: str) -> str:
    """Chain letter -> the suffix used in a per-chain column name ('A' -> 'a')."""
    return "".join(c if c.isalnum() else "_" for c in chain).lower()


def per_chain_columns(target_chains: list[str]) -> list[str]:
    keys = [chain_key(c) for c in target_chains]
    columns = [f"iptm_{k}" for k in keys]
    for template in IPSAE_PER_CHAIN_TEMPLATES:
        columns += [template.format(k=k) for k in keys]
    return columns


def metric_columns(
    target_chains: list[str] | None,
    designed: bool,
    regions: list[str] | None = None,
    low: bool = False,
) -> list[str]:
    """Columns in write order for the requested blocks (target_chains None = no binder block)."""
    regions = regions or []
    columns = list(CORE_TRUST)
    if target_chains is not None:
        columns += BINDER_TRUST
    if designed:
        columns += DESIGNED_TRUST
    columns += [f"{r}_n_res" for r in regions]
    columns += CORE_SCIENCE + (["n_low_plddt"] if low else [])
    if target_chains is not None:
        columns += BINDER_SCIENCE + per_chain_columns(target_chains)
    if designed:
        columns += DESIGNED_SCIENCE
    for r in regions:
        columns += [f"{r}_plddt", f"{r}_plddt_min"]
    return columns + ([LOW_CUTOFF_COLUMN, LOW_TRIM_COLUMN] if low else [])


# --- reading AF3's mmCIF: residues in file order, plus every atom ---


class Residues:
    """Residues of the first model in file order, plus per-atom chain and B-factor.

    File order is the token order AF3 used and the order of atom_plddts. A residue is a
    run of atom records sharing (chain, seq, icode, comp) that also ends when an atom
    name repeats (boltzconf's rule), so repeated numbering never merges residues. """

    def __init__(self) -> None:
        self.chain: list[str] = []            # per residue
        self.comp: list[str] = []             # per residue (ALA, DA, ...)
        self.label_seq: list[int | None] = []  # per residue, None when '.'
        self.atom_first: list[int] = []       # per residue, index of its first atom
        self.atom_count: list[int] = []       # per residue, number of its atom records
        self.chain_order: list[str] = []
        self.atom_chain: list[str] = []       # per atom
        self.atom_bfac: list[float | None] = []  # per atom
        self._key: tuple | None = None
        self._seen: set[tuple[str, str]] = set()

    def add_atom(
        self,
        chain: str,
        comp: str,
        seq: str,
        label_seq: str,
        icode: str,
        atom: str,
        bfac: float | None,
        altloc: str = "",
    ) -> None:
        key = (chain, seq, icode, comp)
        if key != self._key or (atom, altloc) in self._seen:
            self._key = key
            self._seen = set()
            self.chain.append(chain)
            self.comp.append(comp)
            try:
                self.label_seq.append(int(label_seq) if label_seq else None)
            except ValueError:
                self.label_seq.append(None)
            self.atom_first.append(len(self.atom_chain))
            self.atom_count.append(0)
            if chain not in self.chain_order:
                self.chain_order.append(chain)
            elif self.chain_order[-1] != chain:
                raise StructureError(
                    f"chain {chain} appears in more than one block of the file; "
                    "token order cannot be taken from file order"
                )
        self._seen.add((atom, altloc))
        self.atom_count[-1] += 1
        self.atom_chain.append(chain)
        self.atom_bfac.append(bfac)

    def __len__(self) -> int:
        return len(self.chain)


def read_residues(path: Path) -> Residues:
    if not path.exists():
        raise FileNotFoundError(f"structure missing: {path}")
    if not path.name.lower().endswith(".cif"):
        raise StructureError(
            f"{path.name} is not an mmCIF -- af3info reads AF3's own "
            f"<prefix>_model.cif, beside which the confidence JSONs sit"
        )
    try:
        block = gemmi.cif.read(str(path)).sole_block()
    except Exception as e:  # noqa: BLE001 - any parse failure is "unreadable"
        raise StructureError(f"unreadable structure {path.name}: {e}") from e

    def col(*tags: str):
        for tag in tags:
            values = block.find_values(f"_atom_site.{tag}")
            if len(values):
                return [gemmi.cif.as_string(v) for v in values]
        return None

    chain_col = col("auth_asym_id", "label_asym_id")
    atom_col = col("label_atom_id", "auth_atom_id")
    comp_col = col("label_comp_id", "auth_comp_id")
    if None in (chain_col, atom_col, comp_col):
        raise StructureError(f"no usable _atom_site loop in {path.name}")
    seq_col = col("auth_seq_id", "label_seq_id")
    label_seq_col = col("label_seq_id")
    icode_col = col("pdbx_PDB_ins_code")
    alt_col = col("label_alt_id")
    bfac_col = col("B_iso_or_equiv")
    model_col = col("pdbx_PDB_model_num")

    def blank(v: str) -> str:
        return "" if v in ("", ".", "?") else v

    out = Residues()
    first_model = model_col[0] if model_col else None
    for i in range(len(chain_col)):
        if model_col is not None and model_col[i] != first_model:
            continue
        bfac = None
        if bfac_col is not None and blank(bfac_col[i]):
            try:
                bfac = float(bfac_col[i])
            except ValueError:
                bfac = None
        out.add_atom(
            chain=chain_col[i],
            comp=comp_col[i],
            seq=blank(seq_col[i]) if seq_col else "",
            label_seq=blank(label_seq_col[i]) if label_seq_col else "",
            icode=blank(icode_col[i]) if icode_col else "",
            atom=atom_col[i],
            bfac=bfac,
            altloc=blank(alt_col[i]) if alt_col else "",
        )
    if not len(out):
        raise StructureError(f"no atoms in the _atom_site loop of {path.name}")
    return out


# --- the sibling files AF3 wrote ---


def prediction_prefix(path: Path) -> str:
    """'x/d1_model.cif' -> 'd1'; 'x/d1_seed-42_sample-0_model.cif' -> 'd1_seed-42_sample-0'."""
    stem = Path(path.name).stem
    if not stem.endswith("_model") or stem == "_model":
        raise ValueError(
            f"{path.name} is not named <prefix>_model.cif, so AF3's sibling "
            f"<prefix>_confidences.json / <prefix>_summary_confidences.json cannot "
            f"be located -- the input column must hold AF3's own predicted structure"
        )
    return stem[: -len("_model")]


def sibling(path: Path, suffix: str) -> Path:
    return path.parent / f"{prediction_prefix(path)}{suffix}"


def load_json(path: Path, what: str) -> dict:
    if not path.exists():
        raise FileNotFoundError(
            f"{path.name} is missing beside the structure -- {what}; nothing is "
            f"guessed from another model or design"
        )
    with open(path) as f:
        payload = json.load(f)
    if not isinstance(payload, dict):
        raise ValueError(f"{path.name} does not hold a JSON object")
    return payload


def load_confidences(path: Path) -> tuple[dict, np.ndarray]:
    """(the confidences JSON without its matrices, the pae as a float array).

    json.load holds pae and contact_probs as Python lists (~32 B per entry), the
    dominant memory cost: contact_probs is dropped and pae converted before anything else.
    """
    conf = load_json(path, "the PAE matrix and per-atom pLDDT of this model live only there")
    conf.pop("contact_probs", None)
    pae = finite_array(require_key(conf, "pae", path.name), f"{path.name}:pae")
    del conf["pae"]
    return conf, pae


def binder_segment(sequence: str, binder_chain: str, column: str) -> str:
    """The binder's segment of a '/'-chainbreak sequence (segment i is chain 'A' + i)."""
    segments = [seg.strip() for seg in sequence.split("/")]
    index = ord(binder_chain.upper()) - ord("A") if len(binder_chain) == 1 else -1
    if not 0 <= index < len(segments):
        raise ValueError(
            f"--sequence-column {column!r} has {len(segments)} '/'-segment(s), so it "
            f"has no segment for binder chain {binder_chain} (segment i is chain "
            f"chr(ord('A') + i), as alphafold3 letters its chains)"
        )
    if not segments[index]:
        raise ValueError(
            f"--sequence-column {column!r} has an EMPTY segment for binder chain "
            f"{binder_chain}"
        )
    return segments[index]


def chain_sequence(residues: "Residues", chain: str) -> str:
    """One-letter sequence of a chain in file order; non-standard residues read 'X'."""
    return "".join(
        THREE_TO_ONE.get(comp.strip().upper(), "X")
        for c, comp in zip(residues.chain, residues.comp)
        if c == chain
    )


def require_key(payload: dict, key: str, source: str):
    if key not in payload:
        raise ValueError(f"{source} has no '{key}'")
    return payload[key]


def finite_array(value, what: str) -> np.ndarray:
    """A numeric array with every entry finite.

    A JSON null becomes NaN and is refused: it would reach every mean and silently
    defeat the mapping checks, since ``nan > tol`` is False. """
    try:
        arr = np.asarray(value, dtype=float)
    except (TypeError, ValueError) as e:
        raise ValueError(f"{what} is not a numeric array: {e}") from e
    if not np.isfinite(arr).all():
        n_bad = int((~np.isfinite(arr)).sum())
        raise ValueError(
            f"{what} holds {n_bad} non-finite or null value(s); every mean over "
            f"them would be NaN and the mapping checks would pass without checking "
            f"anything"
        )
    return arr


def chain_vector(summary: dict, key: str, n_chains: int) -> np.ndarray:
    """A positional per-chain array from the summary, checked against the chain count."""
    arr = finite_array(require_key(summary, key, "the summary JSON"), f"'{key}'")
    if arr.shape != (n_chains,):
        raise ValueError(
            f"'{key}' has shape {arr.shape} but the prediction has {n_chains} chain(s) "
            f"in token_chain_ids -- the summary and the confidences are not the same "
            f"complex, so its positional chain indices cannot be trusted"
        )
    return arr


def chain_matrix(summary: dict, key: str, n_chains: int) -> np.ndarray:
    """A positional chain x chain array from the summary, checked against the count."""
    raw = require_key(summary, key, "the summary JSON")
    if not isinstance(raw, list) or any(not isinstance(r, list) for r in raw):
        raise ValueError(f"'{key}' in the summary JSON is not a list of lists")
    if len(raw) != n_chains or any(len(r) != n_chains for r in raw):
        shape = f"{len(raw)} x {','.join(sorted({str(len(r)) for r in raw})) or '0'}"
        raise ValueError(
            f"'{key}' is {shape} but the prediction has {n_chains} chain(s) in "
            f"token_chain_ids -- the summary and the confidences are not the same "
            f"complex, so its positional chain indices cannot be trusted"
        )
    return finite_array(raw, f"'{key}'")


def pair_value(pairs: np.ndarray, a: int, b: int) -> float:
    """The SYMMETRISED chain_pair_iptm value (pair[a][b] + pair[b][a]) / 2."""
    return float((pairs[a, b] + pairs[b, a]) / 2.0)


# --- ipSAE: VERBATIM copies of boltzconf_worker.py (source-identical, docstrings included) ---

# calc_d0_array: L = max(26, L), floored at 1.0 (2.0 only for nucleic acids, refused).
IPSAE_L_MIN = 26.0
IPSAE_D0_MIN = 1.0


# The reference's nucleic-acid residue set; here it drives an outright refusal.
NUCLEIC_COMPS = frozenset({"DA", "DC", "DT", "DG", "A", "C", "U", "G"})


def reject_nucleic_acid(residues: "Residues", chains: list[str], path: Path) -> None:
    """Refuse a named chain that is a nucleic acid, so IPSAE_D0_MIN stays honest.

    IPSAE_D0_MIN is hard-coded to the reference's PROTEIN floor of 1.0, and this is
    the check that makes that an asserted invariant rather than an assumption. The
    reference uses 2.0 for any pair involving a nucleic acid, so a protein/DNA
    complex scored with the 1.0 floor would come back with a systematically
    INFLATED ipSAE -- and nothing else here would notice.

    The token-count check does NOT cover this: Boltz tokenises a standard
    nucleotide as ONE token, exactly like an amino acid, so n_tokens == n_res holds
    for a protein/nucleic-acid complex. (That check fires on ligands and modified
    residues, which are tokenised per atom.) Only the component names distinguish
    them, so only this function can.

    Checked for the NAMED chains only (binder + targets): an unnamed chain enters
    no ipSAE pair and no column here.
    """
    bad: dict[str, str] = {}
    for chain, comp in zip(residues.chain, residues.comp):
        if chain in chains and chain not in bad and comp.strip().upper() in NUCLEIC_COMPS:
            bad[chain] = comp.strip().upper()
    if bad:
        detail = ", ".join(f"{c} (has {bad[c]})" for c in sorted(bad))
        raise ValueError(
            f"chain(s) {detail} in {path.name} look like a nucleic acid. This tool "
            f"computes ipSAE with the reference's PROTEIN d0 floor of "
            f"{IPSAE_D0_MIN}; the reference uses 2.0 for any pair involving a "
            f"nucleic acid, so every ipsae_* column would be inflated and every "
            f"trust column would still read clean. Scoring a protein/nucleic-acid "
            f"interface needs the pair-type branch ported first"
        )


def ipsae_d0(n0: np.ndarray) -> np.ndarray:
    """d0 from a residue count -- a port of calc_d0_array() in ipsae.py.

    At L = 26 the Yang & Skolnick formula gives 0.9577, so the 1.0 floor bites for
    every n0res <= 26: a 2-residue and a 20-residue interface share d0 = 1.0 and
    differ only in how many pairs the mean runs over. That is the reference's
    behaviour, and it is why n0res is a column.
    """
    L = np.maximum(IPSAE_L_MIN, np.asarray(n0, dtype=float))
    return np.maximum(IPSAE_D0_MIN, 1.24 * (L - 15.0) ** (1.0 / 3.0) - 1.8)


def ipsae_asym(
    pae: np.ndarray,
    align_tokens: list[int],
    scored_tokens: list[int],
    pae_cutoff: float,
) -> dict:
    """ipSAE for ONE ORDERED chain pair: frame on `align_tokens`, score the others.

    The port of the reference's ``ipsae_d0res_asym`` branch:

        valid[i][j] = pae[i][j] < cutoff          (RAW pae, strict '<')
        n0res(i)    = number of valid j for that i
        d0(i)       = calc_d0_array(n0res(i))
        byres(i)    = mean over valid j of 1 / (1 + (pae[i][j]/d0(i))**2)
        ipSAE       = max over i of byres(i)      (a MAX OF MEANS)

    `pae` must be the raw asymmetric matrix. Feeding the symmetrised
    ``(pae + pae.T) / 2`` would produce a different, undefined quantity that still
    looks like an ipSAE -- the single most likely way to get this silently wrong.

    Returns ``ipsae``/``n0res``/``d0res`` as None when NO pair is under the cutoff
    (the reference reports 0.0 there; see the module docstring for why this does
    not). ``nres_align``/``nres_scored`` are always real counts, 0 included.
    """
    sub = pae[np.ix_(align_tokens, scored_tokens)]
    valid = sub < pae_cutoff
    n0 = valid.sum(axis=1)
    d0 = ipsae_d0(n0)
    ptm = 1.0 / (1.0 + (sub / d0[:, None]) ** 2.0)
    totals = np.where(valid, ptm, 0.0).sum(axis=1)
    byres = np.divide(
        totals, n0, out=np.zeros(len(align_tokens), dtype=float), where=n0 > 0
    )
    nres_align = int((n0 > 0).sum())
    # Unique residue counts by TOKEN INDEX, not residue number (module docstring).
    nres_scored = int(valid.any(axis=0).sum())
    if nres_align == 0:
        return {
            "ipsae": None,
            "n0res": None,
            "d0res": None,
            "nres_align": 0,
            "nres_scored": 0,
        }
    # np.argmax takes the FIRST maximum, as the reference does. The reference scans
    # the whole-complex array whose non-aligned rows are 0, so restricting to the
    # aligned chain picks the same residue whenever any value is positive -- and
    # when none is, this function has already returned None above.
    best = int(np.argmax(byres))
    return {
        "ipsae": float(byres[best]),
        "n0res": int(n0[best]),
        "d0res": float(d0[best]),
        "nres_align": nres_align,
        "nres_scored": nres_scored,
    }


# --- token, chain and atom maps ---


def check_tokens(
    residues: Residues,
    token_chains: list,
    token_res: list,
    path: Path,
    named: list[str],
) -> None:
    """Token i must BE residue i of the CIF (chain and label_seq_id, element by element).

    A residue of a NAMED chain needs an integer label_seq_id (refuses a one-atom ligand
    there); an UNNAMED chain's residue without one (a lone ion) is compared on chain alone.
    """
    n_res = len(residues)
    n_tokens = len(token_chains)
    if n_tokens != n_res:
        raise ValueError(
            f"{n_tokens} tokens but {n_res} residues in {path.name} -- one token per "
            f"residue is this tool's premise (every chain a protein; a multi-atom "
            f"ligand or a modified residue is tokenised per atom), so the token "
            f"indices cannot be residue indices here"
        )
    for i, (t_chain, r_chain) in enumerate(zip(token_chains, residues.chain)):
        if str(t_chain) != r_chain:
            raise ValueError(
                f"token {i} is chain {t_chain} in token_chain_ids but residue {i} of "
                f"{path.name} is chain {r_chain} -- the confidences and the structure "
                f"do not list the same residues in the same order"
            )
    named_set = set(named)
    for i, (t_res, r_res) in enumerate(zip(token_res, residues.label_seq)):
        if r_res is None:
            if residues.chain[i] in named_set:
                raise ValueError(
                    f"residue {i} ({residues.comp[i]}) of NAMED chain "
                    f"{residues.chain[i]} in {path.name} has no integer label_seq_id "
                    f"-- it is not a polymer residue (a one-atom ligand such as an "
                    f"ion is one token, so only this catches it), and its token "
                    f"cannot be checked against token_res_ids"
                )
            continue
        if not isinstance(t_res, int) or t_res != r_res:
            raise ValueError(
                f"token {i} (chain {residues.chain[i]}) is residue {t_res!r} in "
                f"token_res_ids but {r_res} (label_seq_id) in {path.name} -- the "
                f"confidences and the structure are numbered differently"
            )


def block_minima(pae: np.ndarray, tokens: dict[str, list[int]], order: list[str]) -> np.ndarray:
    """R[a][b] = min of the pae block (chain order[a] aligned, order[b] scored)."""
    return np.array(
        [[float(pae[np.ix_(tokens[a], tokens[b])].min()) for b in order] for a in order]
    )


def chain_pae_min_maxdiff(recomputed: np.ndarray, reported: np.ndarray) -> float:
    """max |summary chain_pair_pae_min - recomputed block minimum| (identity order)."""
    return float(np.abs(recomputed - reported).max())


def chain_pae_min_margin(recomputed: np.ndarray, reported: np.ndarray) -> float:
    """The smallest maxdiff over every transposition of two chains.

    At or below CHAIN_PAE_MIN_TOL a summary with those chains swapped would have
    passed the order check.
    """
    n = recomputed.shape[0]
    best = float("inf")
    for i in range(n):
        for j in range(i + 1, n):
            p = list(range(n))
            p[i], p[j] = j, i
            best = min(best, float(np.abs(recomputed[np.ix_(p, p)] - reported).max()))
    return best


# --- the designed region ---


def is_protein(residues: Residues, i: int) -> bool:
    """A polymer residue (integer label_seq_id) that is not a nucleotide."""
    return residues.label_seq[i] is not None and residues.comp[i].strip().upper() not in NUCLEIC_COMPS


def residue_plddt(residues: Residues, atom_plddts: np.ndarray, idx: list[int], what: str) -> np.ndarray:
    """The pLDDT of each residue index in idx: the MEAN of atom_plddts over all atom records of that
    residue (a residue is a contiguous run of atom records, so its atoms are one slice); errors on a residue with none.

    Every plddt_* column and n_low_plddt reads through this one definition. The ipSAE block
    does not (it uses only the PAE matrix).
    """
    empty = [i for i in idx if residues.atom_count[i] == 0]
    if empty:
        raise ValueError(
            f"{len(empty)} residue(s) of {what} have no atom records (first: "
            f"{residues.comp[empty[0]]} {residues.label_seq[empty[0]]}) -- their pLDDT is undefined"
        )
    return np.array(
        [atom_plddts[residues.atom_first[i] : residues.atom_first[i] + residues.atom_count[i]].mean() for i in idx]
    )


def n_below(
    values: np.ndarray, chains: list[str], cutoff: float, trim: int, path_name: str
) -> int:
    """Protein residues with pLDDT STRICTLY below cutoff (a value equal to it is not counted),
    ignoring the first and last ``trim`` residues of EACH chain.

    ``values[k]`` is the pLDDT of the k-th protein residue (file order) and ``chains[k]`` its chain,
    so a chain's residues are contiguous. A chain with <= 2*trim protein residues raises (a silent 0
    would read as 'no low residues').
    """
    keep = np.ones(len(values), dtype=bool)
    start = 0
    for chain in dict.fromkeys(chains):
        n = sum(1 for c in chains if c == chain)
        if trim and n <= 2 * trim:
            raise ValueError(
                f"--low-plddt-trim {trim} ignores {2 * trim} residues but chain {chain} has only "
                f"{n} protein residues in {path_name}: nothing would be left to count there"
            )
        if trim:
            keep[start : start + trim] = False
            keep[start + n - trim : start + n] = False
        start += n
    return int((values[keep] < cutoff).sum())


def parse_segments(text: str) -> list[tuple[int, int]]:
    """'a-b,c-d' -> [(a, b), (c, d)], 1-based inclusive."""
    out: list[tuple[int, int]] = []
    for part in split_list(text):
        start, sep, end = part.partition("-")
        if not sep or not start.strip().isdigit() or not end.strip().isdigit():
            raise ValueError(f"designed segment {part!r} is not 'start-end'")
        out.append((int(start), int(end)))
    if not out:
        raise ValueError("no designed segment")
    return out


def parse_spans(text: str) -> tuple[bool, list[tuple[int, int]]]:
    """'[!]a:b,c:d' -> (complement, [(a, b), (c, d)]); the builder wrote integers only."""
    complement = text.startswith("!")
    spans: list[tuple[int, int]] = []
    for part in split_list(text.lstrip("!")):
        start, sep, end = part.partition(":")
        if not sep or not start.strip().isdigit() or not end.strip().isdigit():
            raise ValueError(f"region span {part!r} is not 'start:end'")
        spans.append((int(start), int(end)))
    if not spans:
        raise ValueError("no region span")
    return complement, spans


def region_positions(text: str, chain: str, n_chain: int, file_name: str) -> list[int]:
    """1-based chain positions of one region; '!' = every residue EXCEPT the listed spans.

    Plain spans must be disjoint; in a complement the listed spans may overlap (the same
    string is valid as ProteinMPNN --fixed-positions, which does not de-duplicate).
    """
    complement, spans = parse_spans(text)
    for start, end in spans:
        if start < 1 or end < start:
            raise ValueError(f"region span {start}:{end} is not 1 <= start <= end")
        if end > n_chain:
            raise ValueError(
                f"region span {start}:{end} runs past chain {chain}, which has {n_chain} "
                f"protein residues in {file_name}"
            )
    if complement:
        covered = {p for start, end in spans for p in range(start, end + 1)}
        positions = [p for p in range(1, n_chain + 1) if p not in covered]
        if not positions:
            raise ValueError(
                f"the complement of the listed spans is empty: they cover all {n_chain} "
                f"residues of chain {chain}"
            )
        return positions
    previous_end = 0
    for start, end in sorted(spans):
        if start <= previous_end:
            raise ValueError(f"region spans overlap at {start}:{end} (previous ends at {previous_end})")
        previous_end = end
    return [p for start, end in sorted(spans) for p in range(start, end + 1)]


# --- the measurement ---


def measure(
    path: Path,
    name: str,
    source: str,
    binder_chain: str | None = None,
    target_chains: list[str] | None = None,
    ipsae_pae_cutoff: float | None = None,
    sequence: str | None = None,
    sequence_column: str = "",
    designed_chain: str | None = None,
    designed_prefix: str = "",
    designed_length: int | None = None,
    designed_segments: str = "",
    region_chain: str | None = None,
    regions: dict[str, str] | None = None,
    partial: dict | None = None,
    low_plddt: float | None = None,
    low_plddt_trim: int = 0,
) -> dict:
    """One prediction -> metrics of the requested blocks; raises on anything that makes them meaningless.

    ``partial`` receives the trust values measured before an error, so an error row still carries them.
    """
    binder_on = binder_chain is not None
    designed_on = designed_chain is not None
    partial = {} if partial is None else partial
    low_on = low_plddt is not None
    prefix = prediction_prefix(path)  # fail on a wrong file before parsing it
    residues = read_residues(path)
    present = residues.chain_order
    partial["chains"] = ",".join(present)
    wanted = [binder_chain, *target_chains] if binder_on else []
    regions = regions or {}
    named = [*wanted, *([designed_chain] if designed_on else []), *([region_chain] if regions else [])]
    absent = [c for c in named if c not in present]
    if absent:
        raise ValueError(
            f"chain(s) {','.join(absent)} absent from {path.name} "
            f"(have: {','.join(present) or 'none'})"
        )

    # --- structure <-> sequence: measured first so it survives a later error ---
    seq_match: int | None = None
    if binder_on and sequence is not None:
        if not sequence.strip():
            raise ValueError(
                f"--sequence-column {sequence_column!r} could not be resolved for this "
                f"design (blank own cell, or absent here and lineage not allowed), so "
                f"the binder_seq_match check that was asked for cannot be made"
            )
        expected = binder_segment(sequence.strip().upper(), binder_chain, sequence_column)
        seq_match = int(chain_sequence(residues, binder_chain) == expected)
        partial["binder_seq_match"] = seq_match

    if binder_on:
        reject_nucleic_acid(residues, wanted, path)

    conf_name = f"{prefix}_confidences.json"
    conf, pae = load_confidences(sibling(path, "_confidences.json"))
    summary = None
    if binder_on:
        summary = load_json(
            sibling(path, "_summary_confidences.json"),
            "the per-chain confidence of this model lives only there",
        )

    # --- token -> residue ---------------------------------------------------
    token_chains = require_key(conf, "token_chain_ids", conf_name)
    token_res = require_key(conf, "token_res_ids", conf_name)
    if pae.ndim != 2 or pae.shape[0] != pae.shape[1]:
        raise ValueError(f"the pae array is {pae.shape}, not a square matrix")
    n_tokens = int(pae.shape[0])
    if not isinstance(token_chains, list) or not isinstance(token_res, list):
        raise ValueError(f"token_chain_ids / token_res_ids in {conf_name} are not lists")
    if len(token_chains) != n_tokens or len(token_res) != n_tokens:
        raise ValueError(
            f"pae is {n_tokens} x {n_tokens} but token_chain_ids has "
            f"{len(token_chains)} entries and token_res_ids {len(token_res)}"
        )
    check_tokens(residues, token_chains, token_res, path, named)
    order = list(dict.fromkeys(str(c) for c in token_chains))  # == present, now

    # --- atom -> residue (the pLDDT path) ----------------------------------
    atom_chains = require_key(conf, "atom_chain_ids", conf_name)
    atom_plddts = finite_array(
        require_key(conf, "atom_plddts", conf_name), f"{conf_name}:atom_plddts"
    ).reshape(-1)
    n_atoms = len(residues.atom_chain)
    if not isinstance(atom_chains, list) or len(atom_chains) != n_atoms or atom_plddts.size != n_atoms:
        raise ValueError(
            f"{path.name} has {n_atoms} atoms but {conf_name} has "
            f"{len(atom_chains) if isinstance(atom_chains, list) else '?'} "
            f"atom_chain_ids and {atom_plddts.size} atom_plddts"
        )
    if [str(c) for c in atom_chains] != residues.atom_chain:
        raise ValueError(
            f"atom_chain_ids in {conf_name} do not follow the atom order of "
            f"{path.name} -- the per-atom pLDDT would be read off the wrong atoms"
        )
    if atom_plddts.min() < 0.0 or atom_plddts.max() > 100.0 or atom_plddts.max() <= 1.0:
        raise ValueError(
            f"atom_plddts span {atom_plddts.min():.3f}-{atom_plddts.max():.3f}; AF3 "
            f"writes pLDDT on a 0-100 scale, so this is not the file assumed"
        )
    if any(b is None for b in residues.atom_bfac):
        raise ValueError(
            f"{path.name} has atoms without a B-factor; AF3 writes pLDDT there, and "
            f"it is the independent check of the atom order"
        )
    bfac = np.asarray(residues.atom_bfac, dtype=float)
    plddt_maxdiff = float(np.abs(atom_plddts - bfac).max())
    if plddt_maxdiff > PLDDT_BFAC_TOL:
        raise ValueError(
            f"atom_plddts and the structure's B-factors disagree by up to "
            f"{plddt_maxdiff:.2f} (tolerance {PLDDT_BFAC_TOL}) -- AF3 writes the same "
            f"per-atom pLDDT into both, so the atom orders are not the same here"
        )

    # --- core ---------------------------------------------------------------
    protein = [i for i in range(len(residues)) if is_protein(residues, i)]
    if not protein:
        raise ValueError(f"no protein residue in {path.name} (chains: {','.join(present)})")
    core_plddt = residue_plddt(residues, atom_plddts, protein, "the file")
    metrics: dict[str, object] = {
        "n_tokens": n_tokens,
        "n_res_struct": len(residues),
        "chains": ",".join(present),
        "plddt_bfac_maxdiff": plddt_maxdiff,
        # Siblings match by PATH; a 1 does not prove identity.
        "stem_matches_name": int(bool(name) and prefix == name),
        "input_source": source,
        "plddt_mean": float(core_plddt.mean()),
        "plddt_min": float(core_plddt.min()),
    }
    if low_on:
        metrics["n_low_plddt"] = n_below(
            core_plddt, [residues.chain[i] for i in protein], low_plddt, low_plddt_trim, path.name
        )
        metrics[LOW_CUTOFF_COLUMN] = float(low_plddt)
        metrics[LOW_TRIM_COLUMN] = low_plddt_trim

    # --- designed region ----------------------------------------------------
    if designed_on:
        chain_idx = [i for i in protein if residues.chain[i] == designed_chain]
        n_chain = len(chain_idx)
        if n_chain != designed_length:
            raise ValueError(
                f"designed chain {designed_chain} has {n_chain} protein residues in "
                f"{path.name} but {designed_prefix}_designed_length is {designed_length}: "
                f"the seg<k> positions count along the designed chain of the generated "
                f"structure, so they do not apply to this file"
            )
        segments = parse_segments(designed_segments)
        previous_end = 0
        for start, end in segments:
            if start < 1 or end < start or end > n_chain:
                raise ValueError(
                    f"designed segment {start}-{end} is not inside chain {designed_chain} "
                    f"(1-{n_chain}) or runs backwards"
                )
            if start <= previous_end:
                raise ValueError(
                    f"designed segments overlap or are unsorted at {start}-{end} "
                    f"(previous segment ends at {previous_end})"
                )
            previous_end = end
        region = [chain_idx[p - 1] for start, end in segments for p in range(start, end + 1)]
        designed_plddt = residue_plddt(
            residues, atom_plddts, region, f"the designed region of chain {designed_chain}"
        )
        metrics["designed_n_res"] = len(region)
        metrics["designed_plddt"] = float(designed_plddt.mean())
        metrics["designed_plddt_min"] = float(designed_plddt.min())

    # --- free regions ---------------------------------------------------------
    if regions:
        chain_idx = [i for i in protein if residues.chain[i] == region_chain]
        for region, text in regions.items():
            try:
                positions = region_positions(text, region_chain, len(chain_idx), path.name)
                values = residue_plddt(
                    residues, atom_plddts, [chain_idx[p - 1] for p in positions],
                    f"region {region} of chain {region_chain}",
                )
            except ValueError as e:
                raise ValueError(f"region {region}: {e}") from e
            metrics[f"{region}_n_res"] = len(positions)
            metrics[f"{region}_plddt"] = float(values.mean())
            metrics[f"{region}_plddt_min"] = float(values.min())

    if not binder_on:
        return metrics

    # --- binder: chain index -> letter --------------------------------------
    n_chains = len(order)
    chain_ptm = chain_vector(summary, "chain_ptm", n_chains)
    pairs = chain_matrix(summary, "chain_pair_iptm", n_chains)
    pae_min = chain_matrix(summary, "chain_pair_pae_min", n_chains)

    tokens: dict[str, list[int]] = {chain: [] for chain in order}
    for token, chain in enumerate(token_chains):
        tokens[str(chain)].append(token)
    recomputed = block_minima(pae, tokens, order)
    pae_min_diff = chain_pae_min_maxdiff(recomputed, pae_min)
    if pae_min_diff > CHAIN_PAE_MIN_TOL:
        raise ValueError(
            f"chain_pair_pae_min in the summary disagrees by up to {pae_min_diff:.2f} A "
            f"with the minimum recomputed from the pae matrix over the "
            f"token_chain_ids blocks (tolerance {CHAIN_PAE_MIN_TOL}) -- the summary's "
            f"positional chain indices are not the chains in token order, so every "
            f"chain_ptm / chain_pair_iptm value would belong to another chain. A "
            f"systematic order difference errors like this on non-confident rows "
            f"but can pass confident ones: distrust this batch's OK rows too"
        )
    pae_min_margin = chain_pae_min_margin(recomputed, pae_min)

    index_of = {chain: i for i, chain in enumerate(order)}
    binder_idx = index_of[binder_chain]
    binder_tokens = tokens[binder_chain]
    target_tokens = {c: tokens[c] for c in target_chains}
    all_target_tokens = [t for c in target_chains for t in target_tokens[c]]

    # Per-residue pLDDT: mean over the residue's atoms, as in every plddt column. It feeds only
    # binder_plddt and binder_plddt_min; ipSAE below reads the PAE alone.
    binder_plddt = residue_plddt(residues, atom_plddts, binder_tokens, f"binder chain {binder_chain}")

    per_target_iptm = [pair_value(pairs, binder_idx, index_of[c]) for c in target_chains]

    metrics.update({
        "binder_n_res": len(binder_tokens),
        "n_target_res": len(all_target_tokens),
        "chain_pae_min_maxdiff": pae_min_diff,
        "chain_pae_min_margin": pae_min_margin,
        "binder_seq_match": seq_match,
        "binder_plddt": float(binder_plddt.mean()),
        "binder_plddt_min": float(binder_plddt.min()),
        "chains_ptm_binder": float(chain_ptm[binder_idx]),
        # Three numbers: an untouched target protomer drags the mean down.
        "iptm_binder_mean": float(np.mean(per_target_iptm)),
        "iptm_binder_max": float(np.max(per_target_iptm)),
        # With one target chain there is no second value, so top2 IS the max.
        "iptm_binder_top2": float(np.mean(sorted(per_target_iptm, reverse=True)[:2])),
        "ipsae_pae_cutoff": float(ipsae_pae_cutoff),
    })

    # Per target chain, in flag order; ipSAE takes the RAW pae, never symmetrised.
    ipsae_pair_max: list[float] = []  # reference convention: 0.0 for "no pair"
    any_ipsae_pair = False
    for chain in target_chains:
        key = chain_key(chain)
        metrics[f"iptm_{key}"] = per_target_iptm[target_chains.index(chain)]

        forward = ipsae_asym(pae, binder_tokens, target_tokens[chain], ipsae_pae_cutoff)
        reverse = ipsae_asym(pae, target_tokens[chain], binder_tokens, ipsae_pae_cutoff)
        available = [v for v in (forward["ipsae"], reverse["ipsae"]) if v is not None]
        if available:
            any_ipsae_pair = True
            pair_max = max(available)
            # On an exact tie the binder->target direction wins, as in boltzconf.
            won_forward = forward["ipsae"] is not None and forward["ipsae"] >= pair_max
            d0res_max = forward["d0res"] if won_forward else reverse["d0res"]
        else:
            pair_max = None
            d0res_max = None
        ipsae_pair_max.append(0.0 if pair_max is None else pair_max)

        metrics[f"ipsae_binder_to_{key}"] = forward["ipsae"]
        metrics[f"ipsae_{key}_to_binder"] = reverse["ipsae"]
        metrics[f"ipsae_max_{key}"] = pair_max
        metrics[f"ipsae_n0res_binder_to_{key}"] = forward["n0res"]
        metrics[f"ipsae_n0res_{key}_to_binder"] = reverse["n0res"]
        metrics[f"ipsae_d0res_max_{key}"] = d0res_max
        # Real counts: 0 means no binder residue is confident about this chain.
        metrics[f"ipsae_nres_binder_{key}"] = forward["nres_align"]
        metrics[f"ipsae_nres_{key}"] = forward["nres_scored"]

    # No-pair chains count 0.0, as in the reference; NA if no chain has a pair.
    metrics["ipsae_binder_mean"] = float(np.mean(ipsae_pair_max)) if any_ipsae_pair else None
    metrics["ipsae_binder_max"] = float(max(ipsae_pair_max)) if any_ipsae_pair else None
    metrics["ipsae_binder_top2"] = (
        float(np.mean(sorted(ipsae_pair_max, reverse=True)[:2])) if any_ipsae_pair else None
    )
    return metrics


# --- output ---


def _fmt(value) -> str:
    if value is None:
        return ""
    if isinstance(value, float):
        return f"{value:.6f}"
    return str(value)


def write_result(
    out_dir: Path,
    name: str,
    status: str,
    path: str,
    metrics: dict,
    columns: list[str],
) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    # Write to a temporary and rename: a killed task must not leave a half-row.
    tmp = out_dir / f".{name}.tsv.tmp"
    with open(tmp, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["name", "status", "path", *columns])
        w.writerow([name, status, path, *(_fmt(metrics.get(c)) for c in columns)])
    tmp.replace(out_dir / f"{name}.tsv")


def main() -> None:
    ap = argparse.ArgumentParser(description="Extra AlphaFold3 info: core, binder and designed-region blocks.")
    ap.add_argument("--task-file", type=Path, required=True,
                    help="Rows 'name, structure, source table, designed length, designed segments, "
                         "designed error, region error, regions, sequence' (tab-separated; the "
                         "sequence is last; regions is 'name=[!]a:b,c:d;...').")
    ap.add_argument("--binder-chains", default="", help="Binder block: the one binder chain.")
    ap.add_argument("--target-chains", default="", help="Binder block: comma-joined target chains, in column order.")
    ap.add_argument("--ipsae-pae-cutoff", type=float, default=None, help="Binder block: PAE cutoff in A.")
    ap.add_argument("--input-column", default="the input structure column",
                    help="Only used to name the column in the 'could not resolve' error.")
    ap.add_argument("--sequence-column", default="",
                    help="Binder block: set when the task file's sequence field was resolved.")
    ap.add_argument("--designed-chain", default="", help="Designed block: the one chain scored.")
    ap.add_argument("--designed-prefix", default="", help="Designed block: the rfd4proteina leaf prefix (error text only).")
    ap.add_argument("--region-chain", default="", help="Free regions: the one chain they index.")
    ap.add_argument("--region-names", default="", help="Free regions: comma-joined names, in column order.")
    ap.add_argument("--low-plddt", type=float, default=None,
                    help="Also count protein residues (whole file) with pLDDT STRICTLY below this cutoff, in (0, 100].")
    ap.add_argument("--low-plddt-trim", type=int, default=None,
                    help="With --low-plddt: ignore the first and last N protein residues of every chain in the count.")
    ap.add_argument("--out-dir", type=Path, required=True)
    args = ap.parse_args(namespace=Args())

    binder = split_list(args.binder_chains)
    targets = split_list(args.target_chains)
    binder_on = bool(binder or targets)
    designed_on = bool(args.designed_chain)
    if binder_on:
        if len(binder) != 1:
            raise ValueError(
                f"--binder-chains must name exactly one chain, got {len(binder)} "
                f"({args.binder_chains!r}): chain_ptm and chain_pair_iptm are per chain"
            )
        if not targets:
            raise ValueError("--target-chains is empty")
        if overlap := sorted(set(binder) & set(targets)):
            raise ValueError(f"chain(s) {','.join(overlap)} are both binder and target")
        if args.ipsae_pae_cutoff is None or args.ipsae_pae_cutoff <= 0:
            raise ValueError("--ipsae-pae-cutoff must be given and > 0 with the binder block")
    elif args.ipsae_pae_cutoff is not None or args.sequence_column:
        raise ValueError("--ipsae-pae-cutoff / --sequence-column need the binder block")
    region_names = split_list(args.region_names)
    if bool(region_names) != bool(args.region_chain) or len(set(region_names)) != len(region_names):
        raise ValueError("--region-chain and --region-names go together, and names are distinct")
    if args.low_plddt is not None and not 0.0 < args.low_plddt <= 100.0:
        raise ValueError(f"--low-plddt must be in (0, 100], got {args.low_plddt}")
    if args.low_plddt_trim is not None and (args.low_plddt is None or args.low_plddt_trim < 0):
        raise ValueError("--low-plddt-trim needs --low-plddt and must be >= 0")
    low_trim = args.low_plddt_trim or 0
    columns = metric_columns(
        targets if binder_on else None, designed_on, region_names, args.low_plddt is not None
    )

    with open(args.task_file) as f:
        members = [line.rstrip("\n").split("\t") for line in f if line.strip()]

    for member in members:
        if len(member) < 2:
            raise ValueError(f"malformed task row {member!r}: expected 'name<TAB>structure'")
        member = member + [""] * (9 - len(member))
        name, src, source, d_length, d_segments, d_error, r_error, r_field, seq_field = member[:9]
        sequence = seq_field if (binder_on and args.sequence_column) else None
        partial: dict = {}
        try:
            if not src.strip():
                raise ValueError(
                    f"could not resolve a structure path from column "
                    f"{args.input_column!r} for this design -- neither on its own row "
                    f"nor on any ancestor (parent_name/parent_table)"
                )
            if designed_on and d_error.strip():
                raise ValueError(f"designed region: {d_error.strip()}")
            if region_names and r_error.strip():
                raise ValueError(f"regions: {r_error.strip()}")
            region_spans = dict(item.split("=", 1) for item in r_field.split(";") if item) if region_names else {}
            if region_names and list(region_spans) != region_names:
                raise ValueError(f"task file regions {list(region_spans)} do not match --region-names {region_names}")
            metrics = measure(
                Path(src), name, source,
                binder_chain=binder[0] if binder_on else None,
                target_chains=targets if binder_on else None,
                ipsae_pae_cutoff=args.ipsae_pae_cutoff,
                sequence=sequence, sequence_column=args.sequence_column,
                designed_chain=args.designed_chain or None,
                designed_prefix=args.designed_prefix,
                designed_length=int(d_length) if designed_on else None,
                designed_segments=d_segments,
                region_chain=args.region_chain or None,
                regions=region_spans,
                partial=partial,
                low_plddt=args.low_plddt,
                low_plddt_trim=low_trim,
            )
            write_result(args.out_dir, name, "OK", src, metrics, columns)
            print(f"{name}: plddt_mean={metrics['plddt_mean']:.1f}"
                  + (f" n_low_plddt={metrics['n_low_plddt']} (<{args.low_plddt}, trim {low_trim})" if args.low_plddt is not None else "")
                  + (f" designed_plddt={metrics['designed_plddt']:.1f} designed_n_res={metrics['designed_n_res']}"
                     if designed_on else "")
                  + "".join(f" {r}_plddt={metrics[f'{r}_plddt']:.1f}" for r in region_names)
                  + (f" binder_plddt={metrics['binder_plddt']:.1f} iptm_binder_max={metrics['iptm_binder_max']:.3f}"
                     if binder_on else ""))
        except Exception as e:  # noqa: BLE001 - errors are recorded as data
            msg = " ".join(str(e).split())  # one line: it lands in a TSV cell
            print(f"{name}: ERROR {msg}", file=sys.stderr)
            # Strings and binder_seq_match survive; every other numeric column is NA.
            write_result(
                args.out_dir, name, f"error: {msg}", "",
                {"input_source": source, **partial,
                 **({LOW_CUTOFF_COLUMN: args.low_plddt, LOW_TRIM_COLUMN: low_trim}
                    if args.low_plddt is not None else {})},
                columns,
            )


if __name__ == "__main__":
    main()
