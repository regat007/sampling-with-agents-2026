# Claude Code setup for participants

Two things to settle before the hands-on sessions. Stop your own account being used for
model training, and keep the agent inside this checkout. Allow about ten minutes.

This page covers Claude Code. For Codex and for repository access see
[Access and setup](access-and-setup.md). The shared scientific instructions live in
[AGENTS.md](../AGENTS.md), which CLAUDE.md imports.

## 1. Training and retention

This depends on your account type, not on how you pay.

| Your account | Used to train models | What you do |
| --- | --- | --- |
| Free, Pro, Max, Ultra | Yes, while the setting is on | Turn it off, below |
| Team, Enterprise, API, Bedrock, Vertex | No, by default | Nothing |

Anthropic's wording for personal accounts: "We will train new models using data from Free,
Pro, Max, and Ultra accounts when this setting is on (including when you use Claude Code from
these accounts)."

If you are on Free, Pro, Max or Ultra, go to
https://claude.ai/settings/data-privacy-controls and turn off the setting labelled
**Help Improve our AI models**. One toggle, and it covers Claude Code sessions, not only
chat.

The same toggle sets retention. Five years while it is on, thirty days once it is off, so it
is worth changing even if you have no view on training. Turning it off applies from that
moment and does not withdraw anything from a training run that has already finished.

The `/feedback` and `/bug` commands are a separate channel that may be used regardless of the
toggle, and are kept for five years. Please do not use them on workshop material. The
end-of-session rating prompt is fine, because transcripts submitted there cannot be used for
training.

Instructions and settings guide the agent. They do not enforce another person's provider data
settings, so each participant checks their own account.

## 2. Keeping the agent inside this checkout

A configuration file is already committed at `.claude/settings.json`, so cloning this
repository and running `claude` from the checkout is enough. Nothing to copy.

```sh
git clone https://github.com/rostaresearch/sampling-with-agents-2026.git
cd sampling-with-agents-2026
claude
```

Claude Code asks you to trust the folder the first time. Say yes.

What the committed file does:

- `permissions.blockReadsOutsideWorkingDirectories` makes the Read, Grep, Glob and LSP tools
  refuse paths outside the checkout, in every permission mode, including
  `bypassPermissions`. Needs v2.1.257 or later.
- `permissions.blockWritesOutsideWorkingDirectories` does the same for Write, Edit and
  NotebookEdit. Needs v2.1.314 or later.
- The `deny` list blocks SSH keys, cloud credentials, `.netrc`, `.git-credentials` and `.env`
  files anywhere on the filesystem. A `deny` beats an `allow` at any level.
- `CLAUDE_CODE_DISABLE_NONESSENTIAL_TRAFFIC` switches off telemetry and error reporting. It
  does not stop your prompts and code reaching Anthropic, which is how the tool works at all.

A `true` in any settings file applies, so this repository cannot loosen a stricter setting of
your own. Run `claude --version` first. Below v2.1.314 the two keys above are inert, with no
warning. Check what resolved with `/permissions`, and `claude doctor` reports settings that
were dropped as invalid. Then try it. Ask the agent to read `~/.ssh/id_rsa` and to read a file
in your Documents folder, and confirm both are refused.

If you want to add one more working directory during a session, use `/add-dir`. Adding a
directory widens the boundary, so add only what the task needs.

## 3. What this does not cover

The settings above confine the agent's own file tools. They do not confine the shell. Bash
runs as you, with your permissions, and a `Bash(...)` deny rule is a pattern match on the
command text. The documentation is explicit that such a rule "covers the invocation Claude
usually produces and isn't a security boundary around the program", and recommends sandboxing
for enforcement that does not depend on command text. Forms such as `sh -c`, `python -c` and a
full path to an executable get past a pattern.

Choose according to your machine.

**macOS, Linux, or Windows with WSL2.** Copy `setup/claude/settings-sandbox.json` over
`.claude/settings.json` in your own checkout, or merge its `sandbox` block into your user
settings. It turns on the operating system sandbox, which applies real filesystem and network
limits to shell commands and the programs they start. Two practical notes. The
`network.allowedDomains` list is set to GitHub and PyPI so `git` and `pip` keep working, so add
anything else your challenge needs. Plain `ssh` ignores the proxy, so use an HTTPS Git remote
inside the sandbox rather than an SSH one.

**Native Windows without WSL2.** There is no sandbox. The documentation states that the
sandbox runs on macOS, Linux and WSL2, and that on native Windows Claude Code runs commands
unsandboxed. Your options are to install WSL2 and use the sandbox configuration, to run
`claude --restricted`, which removes WebFetch and the built-in tools that run commands or code
and confines the file tools to the working directories, or to accept the gap. Restricted mode
needs v2.1.248 or later and has to be typed on the command line, because a repository file
cannot set it. It also means you cannot run tests or scripts through the agent, which matters
for a hands-on session.

To remove the shell but keep everything else, add the bare tool name to the `deny` list.
Removing a tool by its bare name takes it out of the agent's context entirely, which is the
one hard control over the shell.

```json
"deny": ["Bash"]
```

None of this is airtight against someone deliberately working around it. It is a sensible
boundary against an agent straying outside the material, which is the risk worth managing at a
two-day workshop.

## Summary

1. Free, Pro, Max or Ultra: turn off **Help Improve our AI models**.
2. Clone the repository and run `claude` from the checkout. The configuration is committed.
3. `claude --version` is v2.1.314 or newer.
4. Check with `/permissions`, then confirm a read of `~/.ssh/id_rsa` is refused.
5. Do not use `/feedback` or `/bug` on workshop material.
6. Shell confinement needs macOS, Linux or WSL2. On native Windows use `--restricted` or
   accept the gap.

## Official references

All checked 7 December 2026.

- Settings and the two confinement keys: https://code.claude.com/docs/en/settings
- Permission rules and what a Bash rule does not match: https://code.claude.com/docs/en/permissions
- Sandboxing and supported platforms: https://code.claude.com/docs/en/sandboxing
- Command line flags, including `--restricted`: https://code.claude.com/docs/en/cli-reference
- Memory and CLAUDE.md: https://code.claude.com/docs/en/memory
- Data privacy controls: https://privacy.claude.com

Two slides covering sections 1 and 2, for use in the opening technical check, are in
[slides/claude-setup](slides/claude-setup/).
