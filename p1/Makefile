.PHONY: submit

submit: solution.py
	python solution.py
	pandoc writeup.md -o writeup.pdf
	zip submission.zip solution.py result.csv writeup.pdf
