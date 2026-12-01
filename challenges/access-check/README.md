# Technical access check

This synthetic fixture checks that an agent can read an approved repository file and execute a small Python command. It is not a molecular simulation benchmark.

Read files.csv, inspect input.json and run this command from the repository root:

```sh
python3 tools/check_workspace.py
```

The input identifier is SWA-ACCESS-2026-01. The sum of its four values is 10. A successful report contains access_check set to passed and scientific_readiness set to not_assessed. The report is saved in the ignored outputs/ directory.

Participant and external AI use of this generated fixture are approved for the workshop starter. Public release of the overall repository remains a separate decision.
