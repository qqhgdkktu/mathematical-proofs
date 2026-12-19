# Rebuilding the C11 preprints

## Local bounds on five and six uses, 19 December

The editable [Russian proof](../audit/update-20261219/proof-ru.md) produces a [self-contained HTML file](../audit/update-20261219/note.html) and an [A4 PDF](../reports/local-bounds-ru.pdf). The [English summary](../audit/update-20261219/) includes the mathematical verification instructions. Building the documents is optional.

Run from `tasks/depolarizing-threshold/` with Node.js 24 and Google Chrome installed. The renderer uses [this stylesheet](local-bounds.css), embeds the KaTeX fonts and checks the equation count, internal links and page width at 390 and 1110 pixels. Install the rendering tools in a scratch directory to keep the verified files separate.

~~~sh
mkdir -p build/paper build/audit/update-20261219
cp paper/local-bounds.css paper/local-bounds.mjs build/paper/
cp audit/update-20261219/proof-ru.md build/audit/update-20261219/
npm install --prefix build --no-save --package-lock=false marked@17.0.5 katex@0.16.22 playwright@1.62.1
node build/paper/local-bounds.mjs build
~~~

Inspect `build/note.html` and `build/local-bounds-ru.pdf`. The reference PDF has ten pages. Browser versions, fonts and timestamps can change pagination and the PDF digest.

## Stabilizer factors, 17 December

The [English manuscript](stabilizer-factors.md) is in Markdown with mathematical notation. It links to [rStation paper 169](https://rstation.ai/problems/math/papers/169) and the [extracted supplement](../audit/stabilizer-factors/).

## Four and five uses, 16 December

The 16 December [four-use](four-use.tex) and [five-use](five-use.tex) manuscripts are standalone LaTeX sources. Run `tectonic --outdir build paper/four-use.tex` and `tectonic --outdir build paper/five-use.tex` after creating `build` in the C11 task directory. The corresponding files in `reports` use the suffix `-en.pdf`. The [verification guide](../BLOCK-AUDIT.md) is separate from typesetting.

The [Russian technical appendices](appendices-ru.tex) use XeTeX, Babel with Russian hyphenation, and either Times New Roman or Liberation Serif. From the task directory, run `tectonic --outdir build paper/appendices-ru.tex`. The reference run used Tectonic 0.17.0 with Times New Roman. Font differences can change line and page breaks. The PDF in [reports](../reports/appendices-ru.pdf) has 34 pages. For each of the three manuscripts, compare the rendered equations and text. Build timestamps can change PDF hashes.

## Earlier papers

The editable Russian text is in [text_ru.py](text_ru.py). [report.py](report.py) creates the Word file, native footnotes, native Office Math expressions, data table and threshold figure. Run from `tasks/depolarizing-threshold/` in an environment with Python 3.12, python-docx 1.2.0, ReportLab 4.4.9, Poppler and LibreOffice.

~~~sh
python -m pip install python-docx==1.2.0 reportlab==4.4.9
mkdir -p build
TNR="/path/to/Times New Roman.ttf" python paper/report.py build
soffice --headless --convert-to pdf --outdir build build/depolarizing-threshold.docx
pdftoppm -r 110 -png build/depolarizing-threshold.pdf build/page
~~~

Set TNR to an installed Times New Roman font for the figure. The macOS supplemental-font location is the default. The Word styles also use Times New Roman. Font substitution or a different LibreOffice version can change line and page breaks. The distributed PDF was rendered from the distributed Word document. Inspect pagination, equations, source links and notes after rebuilding. Document creation times and PDF object identifiers are not reproducible hashes.

The English appendices are standalone Markdown with mathematics. Start with [the spectral lemma](../notes/spectrum.md) and [the transfer to finite length](../notes/finite.md).

The English paper by Mikita Aharodni is typeset from [preprint.tex](preprint.tex). Both layouts use A4 with a single 160 mm text column. Compile the English version with Tectonic, or run a standard LaTeX distribution until references stabilize.

~~~sh
mkdir -p build
tectonic --outdir build paper/preprint.tex
cp build/preprint.pdf build/depolarizing-threshold-en.pdf
~~~

## Three-use parity threshold, 14 December

The follow-up manuscript is [parity.tex](parity.tex), with [repetition.tex](repetition.tex) included in the same directory. The Russian text is [parity_ru.py](parity_ru.py). The documents use the same page setup and dependencies as above.

~~~sh
mkdir -p build
tectonic --outdir build paper/parity.tex
cp build/parity.pdf build/three-use-parity-en.pdf
python paper/report.py build --parity
soffice --headless --convert-to pdf --outdir build build/three-use-parity.docx
~~~

The editable Word file contains 27 numbered Office Math equations, two data tables and 19 native reference notes. For the calculation, see the [reproduction commands](../README.md#reproduction) and [certificate inventory](../PARITY-AUDIT.md).

## The full three-use result, 14 December

[unrestricted.tex](unrestricted.tex) includes the real singular value reduction in [chamber.tex](chamber.tex). The proof uses the preceding paper for the two poles. The Russian source is [unrestricted_ru.py](unrestricted_ru.py). The editable version contains 27 numbered Office Math equations and 14 native notes. The [verification record](../COVER-AUDIT.md) links the two calculations and their logs.

~~~sh
mkdir -p build
tectonic --outdir build paper/unrestricted.tex
cp build/unrestricted.pdf build/three-use-threshold-en.pdf
python paper/report.py build --unrestricted
soffice --headless --convert-to pdf --outdir build build/three-use-threshold.docx
~~~

## Shorter Dicke blocks, 15 December

The English [entry point](dicke.tex) includes the [opening section](dicke-results.tex). The [Russian source](dicke-ru.md) and [Word generator](dicke_ru.py) produce the editable companion. The [verification guide](../DICKE-AUDIT.md#rebuilding-the-papers) gives the build versions, commands and scope. The [standalone archive](../reports/dicke-blocks-reproducible.zip?raw=true) contains the manuscripts, programs and original transcripts.
