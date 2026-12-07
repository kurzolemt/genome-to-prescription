# Genome to Prescription: Streamlit prototype

Research prototype for the 5HI024 group project (Group 3). Not for clinical use.

## Run

    pip install -r requirements.txt
    streamlit run app.py

## Files

- `app.py`: the user interface (therapy review, rule table, try a genotype, evidence).
- `rules.py`: the rule engine. `python rules.py` checks that it reproduces the stored call of every isolate.
- `data.json`: rule table v1.0, 233 isolates with genotype, calls, MICs and phenotype, and the evaluation results.

## Data source

Vanstokstraeten R, et al. Genotypic resistance determined by whole genome sequencing versus phenotypic
resistance in 234 Escherichia coli isolates. Sci Rep. 2023;13:449. doi:10.1038/s41598-023-27723-z (CC BY 4.0).
Patient context and current therapy in the app are synthetic.
