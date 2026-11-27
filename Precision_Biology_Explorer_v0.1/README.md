# Precision Biology Explorer | v0.1

An exploratory research interface over public molecular, genetic, therapeutic and literature resources. Intended for scientific hypothesis generation, not clinical decisions.

## Run in a browser

1. Upload `app.py`, `evidence.py`, and `requirements.txt` to the root of your GitHub repository (not as a zip file).
2. Visit https://share.streamlit.io/ and sign in with GitHub. If the repository is private, review the permissions required for private-repository deployment. You may instead run locally to avoid granting these permissions.
3. Create an app from an existing repository; select your repository, branch (often `main`) and entrypoint `app.py`. Deploy. Verify the resulting app's sharing settings before using it.
4. Search for MAP4K1 as a gene, or uterine leiomyoma as a disease; explicitly confirm the matching entity. Inspect each panel and export a source response.

## Run locally (optional)

Use Python 3.11 or 3.12 in a fresh virtual environment:

```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m streamlit run app.py
```

## Sources and interpretation

- Open Targets GraphQL: https://platform-docs.opentargets.org/data-access/graphql-api. Association scores are prioritisation scores, not probabilities or causal estimates. Indirect evidence is off by default. Clinical candidates are not proof of approval or efficacy; tractability is not a measure of treatment benefit.
- GWAS Catalog REST v2: https://www.ebi.ac.uk/gwas/docs/programmatic-access/rest-api/. Study results are bounded and trait mapping must be checked; gene proximity is not causality. Ancestry is provided per study, not aggregated across potentially overlapping cohorts. Unknown response structures are surfaced for inspection.
- Europe PMC: https://europepmc.org/RestfulWebService. Independent query-based publication retrieval, not a systematic review or automatic linkage to association evidence.

Each response can be exported with its source, query and retrieval time. Tables are bounded and may be incomplete. A failed request does not mean no evidence. Check database terms, version and original papers before publishing or reusing data.

## Status

Initial prototype. Python syntax and selected parsing functions checked offline. Live service requests and Streamlit deployment have not been verified in the build environment; API schemas can change. Inspect reported errors and raw response records during initial deployment. Sex and age expression, tissue/cell data, comparative analyses, and aggregate population statistics are not implemented.

Search terms are transmitted to external services. Do not enter confidential research, personal information or patient data. No API keys are required for these endpoints. No licence is assigned to this code in this starter; review upstream database and software terms separately.
