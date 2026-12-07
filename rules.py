"""Rule engine for the Genome to Prescription concept (rule table v1.0).

Research prototype. Not for clinical use. The rules have not been reviewed
by a clinical microbiologist.
"""
import json
import re
from pathlib import Path

DATA = json.loads((Path(__file__).parent / "data.json").read_text(encoding="utf-8"))
AGENTS = DATA["agents"]
LABELS = DATA["labels"]
RULES = DATA["rules"]
CALL_TEXT = {"R": "Resistance predicted", "N": "No determinant found", "U": "Genotype not informative"}
RANK = {"N": 0, "U": 1, "R": 2}

# Alleles that ResFinder reports and that could not be classified from the
# literature. They are read as TEM-1 or SHV-1 (see the paper, Methods).
AMBIGUOUS = {"TEM-98", "TEM-99", "TEM-135", "TEM-206", "SHV-102"}


def classify(gene: str, ambiguous_as: str = "PEN") -> str:
    """Return the determinant class of one gene or mutation name."""
    g = gene.replace("bla", "").strip()
    if "ampC" in gene or re.match(r"(CMY|DHA|ACT|FOX|MOX|ACC)-", g):
        return "AMPC"
    if re.match(r"CTX-M-", g) or g in ("TEM-52", "TEM-52C"):
        return "ESBL"
    if re.match(r"(KPC|NDM|VIM|IMP)-", g):
        return "CARBA"
    if re.match(r"OXA-(48|181|232|244)$", g):
        return "OXA48"
    if g == "OXA-1":
        return "OXA1"
    if g in ("OXA-2", "CARB-2"):
        return "PEN_OTHER"
    if g in ("TEM-1", "TEM-1A", "TEM-1B", "TEM-1C", "TEM-1D", "SHV-1"):
        return "PEN"
    if g in ("TEM-30", "TEM-31", "TEM-32", "TEM-33", "TEM-34", "TEM-40", "TEM-54"):
        return "IRT"
    if g in AMBIGUOUS:
        return ambiguous_as
    return "UNCLASS"


def calls_for_classes(classes):
    """Most restrictive call per agent over the classes found."""
    classes = list(classes) or ["NONE"]
    return {a: max((RULES[c][a] for c in classes), key=RANK.get) for a in AGENTS}


def calls_for_genes(genes, ambiguous_as: str = "PEN"):
    classes = sorted({classify(g, ambiguous_as) for g in genes}) or ["NONE"]
    return classes, calls_for_classes(classes)


def basis(classes, calls, agent):
    if classes == ["NONE"]:
        return "No beta-lactamase gene found"
    if calls[agent] == "N":
        return "No determinant for this agent among the genes found"
    return "; ".join(RULES[c]["label"] for c in classes if RULES[c][agent] == calls[agent])


def compare(call, phenotype):
    """Compare a genotype call with the phenotype (S, I or R)."""
    if call == "U":
        return "Genotype gave no call"
    if call == "R":
        return "Agrees" if phenotype == "R" else f"Major error: predicted resistant, tested {phenotype}"
    return "Very major error: no determinant, tested R" if phenotype == "R" else "Agrees"


if __name__ == "__main__":
    # Self-check: the engine must reproduce the stored call of every isolate.
    bad = [i["k"] for i in DATA["isolates"]
           if calls_for_genes([g for g in i["g"]])[1] != i["t"]]
    print(f"{len(DATA['isolates'])} isolates checked, {len(bad)} mismatches", bad[:5])
