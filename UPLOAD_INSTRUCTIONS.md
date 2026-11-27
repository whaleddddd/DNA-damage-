# Upload instructions

GitHub account `whaleddddd` has `pull=true` and `push=false` on `RainaYuWang/dox-pkpd` at preparation time; therefore **nothing was uploaded to GitHub**.

## Suggested review workflow

1. Connect a GitHub account with push permission to `RainaYuWang/dox-pkpd`, or have the repository owner grant write permission.
2. Download this archive and unpack it. `repo_changes/` contains paths relative to the repository root.
3. On a separate branch, copy `repo_changes/*` (including its `docs/` and `notebooks/` folders) into your local repository, replacing only `README.md`. Existing code/data files stay untouched.
4. Review `git diff -- README.md docs/DATA_SOURCES.md notebooks/` and commit/push the branch. Open a PR into `main`.
5. `original_upload/` contains the exact 5.6 MB supplied notebook, unchanged. It is included for traceability **but is not intended to be committed**.

Notebook validation: syntax only; the repeated-code notebook is not yet an independently tested end-to-end workflow.
