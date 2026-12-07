# Claude Code setup slides

Two slides for the opening technical check, matching sections 1 and 2 of
[Claude Code setup for participants](../../claude-code-setup.md).

| File | Slide |
| --- | --- |
| `project/slides/training.html` | Stop your sessions being used for training |
| `project/slides/folder.html` | Keep Claude inside the project folder |

`project/deck.json` holds the order and fonts, and `project/deck.css` holds the shared
styling. Speaker notes are the `<aside>` block at the bottom of each slide file, so editing
the notes means editing that block.

These are source files for a Claude slides artifact and are kept here so the content is
versioned with the rest of the material. They are not a standalone web page and will not
render correctly by opening the HTML directly in a browser, because the shared CSS and the
slide canvas are supplied by the deck. To present them, either rebuild the deck from these
files or read the content from this repository.
