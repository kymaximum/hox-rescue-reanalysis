.PHONY: all fetch annotate counts qc de concordance restoration figures test clean
PY ?= python

all: figures

fetch:       ; $(PY) src/00_fetch_geo.py
annotate:    ; $(PY) src/01_build_tx2gene.py
counts:      ; $(PY) src/02_tximport.py
qc:          ; $(PY) src/03_qc.py
de:          ; $(PY) src/04_differential.py
concordance: ; $(PY) src/05_concordance.py
restoration: ; $(PY) src/06_restoration.py
figures:     ; $(PY) src/07_figures.py

test:  ; $(PY) -m pytest -q tests
clean: ; rm -rf work results
