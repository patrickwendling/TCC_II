# Compilador: pdflatex (mesma configuração do TCC I)
$pdf_mode = 1;
$pdflatex = 'pdflatex -synctex=1 -interaction=nonstopmode -file-line-error %O %S';

# Backend bibliográfico: Biber (necessário para biblatex-abnt)
$bibtex_use = 2;
