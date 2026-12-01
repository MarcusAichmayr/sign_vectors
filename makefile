.PHONY: install test doc doc-pdf

install:
	python3 -m pip install --upgrade .

test:
	PYTHONPATH=. python3 -m sage.doctest sign_vectors/

doc:
	cd docs && make html

doc-pdf:
	cd docs && make latexpdf
