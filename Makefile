PYTHON ?= python3

.PHONY: help install test verify verify-quick demo scaling paper check
help:
	@echo 'install       Install the numerical prototype and dependencies'
	@echo 'test          Run package smoke tests and numerical regressions'
	@echo 'verify        Reproduce the 700-case and 38-case verification suites'
	@echo 'verify-quick  Run reduced verification suites'
	@echo 'demo          Solve the example arrangement'
	@echo 'scaling       Print sparse graph sizes and operation counters'
	@echo 'paper         Compile the manuscript and verification report'
	@echo 'check         Run tests and full verification'
install:
	$(PYTHON) -m pip install -e .
test:
	$(PYTHON) -m unittest discover -s tests -v
verify:
	$(PYTHON) scripts/verify.py
verify-quick:
	$(PYTHON) scripts/verify.py --quick
demo:
	$(PYTHON) -m shortestpath --input examples/arrangement.json
scaling:
	$(PYTHON) -m shortestpath --scaling
paper:
	mkdir -p build/paper
	pdflatex -interaction=nonstopmode -halt-on-error -output-directory=build/paper paper/line_arrangement_hull_proof.tex
	pdflatex -interaction=nonstopmode -halt-on-error -output-directory=build/paper paper/line_arrangement_hull_proof.tex
	pdflatex -interaction=nonstopmode -halt-on-error -output-directory=build/paper paper/line_arrangement_verification_report.tex
	pdflatex -interaction=nonstopmode -halt-on-error -output-directory=build/paper paper/line_arrangement_verification_report.tex
check: test verify
