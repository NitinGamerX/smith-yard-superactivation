# Reports

| File | Contents |
|---|---|
| `intermediate_report.tex` | LaTeX source of the intermediate report: summary of the paper, our reproduction, and directions for further work |
| `intermediate_report.pdf` | Compiled preview of the same report |

## Compiling

The `.tex` file is self-contained (figures are drawn with TikZ, the code listing
is embedded, the bibliography is inline). Compile it on Overleaf, or locally with

```bash
pdflatex intermediate_report.tex
pdflatex intermediate_report.tex   # second run resolves references
```

The preview PDF was compiled without the Latin Modern font package, so fonts
and page breaks differ slightly from an Overleaf build.

The final report will be added here when the follow-up work is complete.
