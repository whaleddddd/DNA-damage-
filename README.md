# Python notebook: Fig. 3 PK–PD and exploratory mechanism extensions

Notebook: [`dox_pkpd_fig3_python.ipynb`](dox_pkpd_fig3_python.ipynb).

This is the user-supplied research notebook, copied into a **new file** for version control. Edits to the copy only: (1) remove one erroneous leading space in the repeated `bound_concentration` definition, cell 89 in the uploaded version; (2) clear existing cell outputs and execution counters, reducing diff noise. **No equations, model constants, fitting bounds, numerical logic or cell order were intentionally changed.** The exact original upload remains outside the proposed repository changes in the delivery archive.

The notebook contains concatenated stages of development rather than a single packaged API: MATLAB Fig. 3 Python translation, CB profiles, M1 memory, M2B contributions, H1/H2 double-Hill exploration, and M3 arrest/recovery/death. Some sections re-import libraries, reassign parameters and redefine helpers (including `hill`). Restart the kernel before a full attempt; execute sequentially and review the results at each new model heading. Running only selected cells from a dirty kernel can produce inconsistent results.

```bash
python -m pip install -r notebooks/requirements.txt
jupyter lab notebooks/dox_pkpd_fig3_python.ipynb
```

Run the notebook with working directory set to the repository root when using relative paths, or set `REPO_ROOT` to a checkout. The notebook can fetch sources from GitHub; for controlled provenance ensure all stages resolve the **same source revision**. The opening Python-port section currently fetches `main`, while later sections use pinned commit `0faa602ff20831d96750bc1a8725cd8f2e1cfc25`. Do not treat this combined notebook as a fully verified reproduction until consistency and end-to-end runtime checks have been completed.

The M3 section uses **Fit A** with the original M0 PD parameters fixed, so its AICc/parameter counting should not be treated as directly comparable to an entirely refitted model. Baseline MATLAB M0 has 14 fitted parameters including `kBF`; conditional-PK Python comparisons may use 13 parameters. Future studies should prioritize held-out predictions, error-model choice, model-input robustness, and parameter identifiability.

For the experimental observations, PK parameter provenance and simulated CB sources, see [`../docs/DATA_SOURCES.md`](../docs/DATA_SOURCES.md).
