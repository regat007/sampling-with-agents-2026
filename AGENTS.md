# Instructions for coding agents

## Start with the actual files

Read README.md, the relevant challenge README.md and its files.csv. Identify the paths and versions you inspected. Follow documented sharing restrictions. A pending permission is a preparation task for the owner, not permission to submit that material to an external service.

Run the workspace check from the repository root with:

```sh
python3 tools/check_workspace.py
```

This checks access and basic execution. It does not validate simulation software or scientific results.

## Scientific work

- State the scientific question, observable, physical system and chemical state before proposing calculations.
- Preserve units, temperatures, ensembles, state definitions, model versions and random seeds where relevant.
- Separate free energies, pathways, equilibrium populations, physical rates and algorithmic sampling speed. Explain any assumptions needed to infer one from another.
- Distinguish a proposed calculation, an attempted run and a completed result. Report failures and missing inputs plainly. Do not invent results or references.
- Keep reference inputs unchanged. Put generated outputs in outputs/ or a challenge-local outputs/ directory.
- For a result, record the input version, command, environment, runtime, seed if relevant, output location and validation outcome. Label precomputed results and their provenance.
- Compare methods using an agreed computational budget and an appropriate reference or consistency check. Explain uncertainty and any remaining limitation.

## Contributions

Use a focused branch and a reviewable pull request. Include what changed, why, what was run and what remains unverified. Ask the table's scientific lead to review conclusions. Keep large datasets in agreed storage and reference them through the manifest.

Repository instructions do not configure a provider's training, storage or retention settings. Check the actual participant tool and account settings against the owner's permission before using contributed material. Keep credentials and private administrative correspondence outside this repository.
