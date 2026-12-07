# Access and setup

## Before adding contributors

Keep [the workshop repository](https://github.com/rostaresearch/sampling-with-agents-2026) private. The repository URL is not an invitation. Through the owner's collaborator settings, invite each approved participant using their GitHub username or the email address linked to their GitHub account. Ask which agent or coding interface they plan to use. Participants who only need to read or download the materials can receive a separate access-controlled ZIP without a GitHub account.

Each participant uses their own account and connection. The organiser's successful connection does not test another person's access.

## Local agent

Accept the GitHub invitation, clone the private repository using your own authorised Git credentials, and open that checkout in the coding agent. Install Python 3 if needed for the small workspace check. Scientific software requirements belong in each challenge brief.

## Codex Cloud

Confirm that your connected GitHub account can access the repository and that the selected environment includes it. Each person uses their own GitHub connection. Start a task in the intended environment and ask it to read the files below. Commit agreed work so other tasks and participants can retrieve it.

Official setup reference, checked 1 December 2026: https://help.openai.com/en/articles/20001545-using-codex-cloud

## Shared instructions

Codex uses the repository's AGENTS.md. The short CLAUDE.md imports those same instructions for Claude Code. Participants using Claude Code should also read [Claude Code setup for participants](claude-code-setup.md), which covers the provider training setting and the committed configuration that keeps the agent inside this checkout. Other agents should be explicitly asked to read AGENTS.md. Instructions guide the agent and do not enforce repository access or provider data settings.

Official references:

- https://learn.chatgpt.com/docs/agent-configuration/agents-md
- https://code.claude.com/docs/en/memory

## A prompt for each participant to try

> Read AGENTS.md, challenges/access-check/README.md and challenges/access-check/files.csv. Tell me which input is listed and its sharing status. Open the approved input and report its record_id. Run python3 tools/check_workspace.py. Report the actual access_check result, errors, warnings and Git revision if available. Explain what this check does and what scientific setup is still untested.

Expected synthetic identifier: SWA-ACCESS-2026-01. Expected sum: 10. The agent must inspect the actual files and run the command before reporting success.

If it fails, record the failing stage: repository invitation, agent connection, environment checkout, Python execution or missing input. Send the error with private credentials removed to the agreed technical helper.

For the scientific baseline, repeat the exercise with the selected challenge's approved files and documented command. Record hardware, runtime and the validation result. A short precomputed analysis can be an agreed fallback for a simulation that takes too long.
