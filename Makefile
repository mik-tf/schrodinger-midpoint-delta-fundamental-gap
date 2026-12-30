PYTHON ?= python3
MDTEXPDF ?= mdtexpdf
PAPER_PDF := schrodinger-midpoint-delta-fundamental-gap.pdf

.PHONY: all check c99 figures pdf lean sums verify-sums clean

all: check figures pdf

check: results/verify_delta_gap.txt

results/verify_delta_gap.txt: code/verify_delta_gap.py
	@mkdir -p results
	$(PYTHON) -B $< > $@
	@tail -n 5 $@

c99:
	bash code/verify_c99.sh

figures:
	$(PYTHON) -B code/make_figures.py

pdf: $(PAPER_PDF) intro/intro.pdf

$(PAPER_PDF): paper.md $(wildcard figures/*.png)
	$(MDTEXPDF) convert --read-metadata $< $@

intro/intro.pdf: intro/intro.md $(wildcard figures/*.png)
	cd intro && $(MDTEXPDF) convert --read-metadata intro.md intro.pdf

lean:
	cd lean && lake exe cache get && lake build && lake env lean AxiomsCheck.lean && lake env leanchecker MidpointDeltaGap.Core

sums:
	find README.md paper.md $(PAPER_PDF) intro code figures lean/MidpointDeltaGap lean/MidpointDeltaGap.lean lean/Challenge.lean lean/AxiomsCheck.lean lean/lakefile.lean lean/lean-toolchain lean/lake-manifest.json results references.bib -maxdepth 2 -type f ! -name SHA256SUMS ! -name '*.pyc' | LC_ALL=C sort | xargs sha256sum > results/SHA256SUMS

verify-sums:
	sha256sum -c --quiet results/SHA256SUMS

clean:
	rm -f $(PAPER_PDF) intro/intro.pdf
