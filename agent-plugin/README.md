# Cellucid for your AI app

Ask your AI app to analyze a single-cell file on your computer:

> Using Cellucid, analyze pbmc.h5ad.

It opens the file in [Cellucid](https://app.cellucid.com), goes from the counts to
clusters, cell types and markers, or answers the one question you have, and leaves the
figures, the tables, a methods text and a session in a folder of yours. You can open
the session in Cellucid and see, undo or go on with every step. No key of your own is
needed.

## Install it

- **Claude Desktop** needs no plugin: open
  [cellucid.mcpb](https://app.cellucid.com/cellucid.mcpb) and press Install.
- **ChatGPT on the computer, Codex, Claude Code, Grok Build** (formerly Cursor) and
  other apps that can run commands: send yours this sentence.

  > Set up Cellucid in this app: it analyzes single-cell data on my computer. Follow https://app.cellucid.com/setup.md. It installs uv (from Astral) and the Cellucid plugin (from the Theis lab, on GitHub), and downloads about 130 MB. Ask me before each.

- **VS Code:** [install the plugin](https://vscode.dev/redirect?url=vscode%3A%2F%2Fchat-plugin%2Finstall%3Fsource%3Dtheislab%252Fcellucid-plugin%26plugin%3Dcellucid).

By hand, with [uv](https://docs.astral.sh/uv/getting-started/installation/) installed.
The first line fetches Cellucid, so that the app does not wait for it; the second is for
Claude Code, the third for Codex and ChatGPT:

```bash
uvx --python ">=3.11,<3.15" cellucid --version
claude plugin marketplace add theislab/cellucid-plugin && claude plugin install cellucid@cellucid
codex plugin marketplace add theislab/cellucid-plugin && codex plugin add cellucid@cellucid
```

## What is in it

- `.mcp.json`: how the app starts Cellucid's server on your computer, without a
  window. uv takes the newest release from [PyPI](https://pypi.org/project/cellucid/).
- `skills/analyze/`: how a sound analysis goes, from counts to figures and a methods
  text. When you allow it, Claude Code uses Cellucid's own tools for that request
  without asking for each. Cellucid still asks you itself before it opens a file outside
  the folders you let it use, or deletes anything you saved.

Your data stay on your computer. Your AI app reads names, counts, summaries, results
and pictures of them; which folders it may use, and what else you decide, is in
[Local agents](https://docs.cellucid.com/en/latest/user_guide/python_package/d_viewing_apis/18_local_agents_mcp.html).

This repository is written from
[`cellucid-python`](https://github.com/theislab/cellucid-python/tree/main/agent-plugin):
questions and changes go there. To try a change from a checkout of it:
`claude --plugin-dir agent-plugin`.
