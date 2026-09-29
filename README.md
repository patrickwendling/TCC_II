# TCC II — Etapa prática e artigo de resultados

| Pasta | Conteúdo |
|---|---|
| `codigo/` | Código dos experimentos — ver `codigo/README.md` |
| `artigo/` | LaTeX do artigo: `TCC2_main.tex`, `referencias.bib`, `UNISINOSartigo.cls`, `images/` |

## Compilar o artigo

```
cd artigo
latexmk TCC2_main.tex
```
ou pdfLaTeX → biber → pdfLaTeX → pdfLaTeX (mesma cadeia do TCC I; no Overleaf funciona direto).
