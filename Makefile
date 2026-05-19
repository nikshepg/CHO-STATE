.PHONY: figures pathways thesis clean

pathways:
	python3 scripts/pathway_enrichment.py

figures:
	python3 scripts/regenerate_figures.py

thesis:
	cd thesis && tectonic thesis.tex

clean:
	rm -f thesis/*.aux thesis/*.bbl thesis/*.blg thesis/*.lof thesis/*.log thesis/*.lot thesis/*.out thesis/*.toc
	rm -rf scripts/__pycache__
