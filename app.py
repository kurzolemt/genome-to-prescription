"""Streamlit prototype of the genotype-guided therapy review card.

Run with:  streamlit run app.py
Research prototype. Not for clinical use.
"""
import pandas as pd
import streamlit as st

from rules import AGENTS, CALL_TEXT, DATA, LABELS, RULES, basis, calls_for_classes, compare

st.set_page_config(page_title="Genome to Prescription", layout="wide")
ISO = {i["k"]: i for i in DATA["isolates"]}
COLOUR = {"R": "#c2540a", "N": "#0b6aa8", "U": "#6b7480"}


def pill(call):
    return (f"<span style='border:1px solid {COLOUR[call]};color:{COLOUR[call]};"
            f"border-radius:999px;padding:2px 9px;font-size:0.85em;white-space:nowrap'>{CALL_TEXT[call]}</span>")


def html_table(rows, header):
    head = "".join(f"<th style='text-align:left;padding:6px 8px'>{h}</th>" for h in header)
    body = "".join("<tr>" + "".join(f"<td style='padding:6px 8px;border-top:1px solid #8884'>{c}</td>" for c in r) + "</tr>"
                   for r in rows)
    st.markdown(f"<table style='width:100%;border-collapse:collapse'><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table>",
                unsafe_allow_html=True)


st.title("Genome to Prescription")
st.caption("Genotype-guided therapy review for E. coli bloodstream infection. Beta-lactams only.")
st.warning("Research prototype, not for clinical use. Genotypes, MICs and calls are real data from 233 blood isolates "
           "(Vanstokstraeten et al., Sci Rep 2023). Patient context and current therapy are synthetic. "
           "The rules have not been reviewed by a clinical microbiologist.")

review, rule_tab, try_tab, evidence = st.tabs(["Therapy review", "Rule table", "Try a genotype", "Evidence"])

with review:
    left, right = st.columns([1, 2.4])
    with left:
        demo = {f"{d['title']} ({d['k']})": d for d in DATA["demo"]}
        source = st.radio("Case source", ["Teaching cases", "Any isolate"], horizontal=True)
        if source == "Teaching cases":
            choice = st.selectbox("Teaching case", list(demo))
            key = demo[choice]["k"]
            st.caption(demo[choice]["note"])
        else:
            key = st.selectbox("Isolate", list(ISO),
                               format_func=lambda k: f"{k} · {' + '.join(ISO[k]['c']).replace('NONE', 'no determinant')}")
        tx = st.selectbox("Current therapy (synthetic)", AGENTS, index=AGENTS.index("CTX"), format_func=LABELS.get)
        conflicts = [i for i in DATA["isolates"] if i["t"][tx] == "R"]
        st.subheader("Stewardship worklist")
        st.caption(f"{len(conflicts)} of {len(ISO)} isolates would conflict with {LABELS[tx].lower()} at the genotype step.")
        st.dataframe(pd.DataFrame([{"Isolate": i["k"], "Year": i["y"], "Classes": " + ".join(i["c"])}
                                   for i in sorted(conflicts, key=lambda i: -i["y"])]),
                     hide_index=True, height=220)
    with right:
        iso = ISO[key]
        step = st.radio("Clock", ["1. Blood culture positive (hour 0)",
                                  "2. Genotype arrives (about hour 4, best case)",
                                  "3. Phenotype arrives (about hour 34)"], index=1, horizontal=True)
        st.markdown(f"**Isolate** `{iso['k']}` · **Year** {iso['y']} · **Sequence type** {iso['st']} · "
                    f"**Current therapy** {LABELS[tx]}")
        if step.startswith("1"):
            st.info("Gram-negative rods reported by telephone. The prescriber reviews therapy without "
                    "resistance data until a result arrives.")
        elif step.startswith("2"):
            st.markdown("**Determinants found:** " + (", ".join(f"`{g}`" for g in iso["g"]) or "none"))
            if iso["t"][tx] == "R":
                st.error(f"Current therapy conflicts with the genotype: resistance to {LABELS[tx].lower()} is "
                         f"predicted ({basis(iso['c'], iso['t'], tx)}). This card interrupts the prescriber.")
            else:
                extra = " The genotype is not informative for the current agent: wait for AST." if iso["t"][tx] == "U" else ""
                st.info("No conflict with current therapy. The prescriber is not interrupted. "
                        "The result goes to the stewardship worklist." + extra)
            if "ESBL" in iso["c"]:
                st.warning("ESBL gene found. Piperacillin-tazobactam is not recommended as definitive therapy, "
                           "whatever its predicted susceptibility (MERINO trial).")
            html_table([[LABELS[a] + (" (current)" if a == tx else ""), pill(iso["t"][a]), basis(iso["c"], iso["t"], a)]
                        for a in AGENTS], ["Agent", "Call", "Basis"])
            st.caption('Rule table v1.0, ResFinder genotype. "No determinant found" is not proof of susceptibility. '
                       "AST replaces this card when it arrives.")
        else:
            wrong = [a for a in AGENTS if "error" in compare(iso["t"][a], iso["p"][a])]
            msg = (f"Phenotype for current therapy ({LABELS[tx]}): {iso['p'][tx]}, MIC {iso['m'][tx]} mg/L. "
                   + (f"The genotype call was wrong for {len(wrong)} agent(s) in this isolate." if wrong
                      else "Every informative genotype call agreed with the phenotype."))
            (st.error if iso["p"][tx] == "R" else st.success)(msg)
            html_table([[LABELS[a] + (" (current)" if a == tx else ""), iso["m"][a], f"<b>{iso['p'][a]}</b>",
                         pill(iso["t"][a]), compare(iso["t"][a], iso["p"][a])] for a in AGENTS],
                       ["Agent", "MIC, mg/L", "Phenotype", "Earlier genotype call", "Comparison"])
            st.caption("S: susceptible. I: susceptible, increased exposure. R: resistant. "
                       "EUCAST breakpoints as applied in the source study.")

with rule_tab:
    st.write("Each beta-lactamase gene belongs to a determinant class. When an isolate carries several classes, "
             "the most restrictive call applies.")
    html_table([[RULES[c]["label"]] + [pill(RULES[c][a]) for a in AGENTS] for c in RULES],
               ["Determinant class"] + [LABELS[a] for a in AGENTS])

with try_tab:
    picked = st.multiselect("Determinant classes reported by the laboratory",
                            [c for c in RULES if c != "NONE"], format_func=lambda c: RULES[c]["label"])
    calls = calls_for_classes(picked)
    html_table([[LABELS[a], pill(calls[a])] for a in AGENTS], ["Agent", "Call"])

with evidence:
    st.write("Rule set against broth microdilution with EUCAST breakpoints, 233 blood isolates. Sensitivity, "
             "specificity and predictive values are calculated among isolates with an informative call.")
    ev = pd.DataFrame(DATA["evaluation"])
    out = pd.DataFrame({"Agent": ev["agent"], "Resistant": ev["pheno_R"],
                        "Calls R / U / N": ev["call_R"].astype(str) + " / " + ev["call_U"].astype(str) + " / " + ev["call_N"].astype(str),
                        "Sensitivity %": ev["sens"], "Specificity %": ev["spec"], "PPV %": ev["PPV"], "NPV %": ev["NPV"],
                        "Very major errors": ev["FN"], "Major errors": ev["FP"]})
    st.dataframe(out, hide_index=True)
    st.caption("Limits: one hospital, isolates from 1985 to 2018, 11 ESBL-gene isolates, no carbapenemase, "
               "no meropenem resistance. Cefotaxime stands in for ceftriaxone, which was not tested.")
