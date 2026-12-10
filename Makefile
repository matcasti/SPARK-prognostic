# The whole workflow as make targets. Run from the project root: `make help`.
export LANG := en_US.UTF-8
export LC_ALL := en_US.UTF-8
# Apple's compiler first: a Homebrew LLVM earlier in PATH cannot build the C++ filter
export PATH := /usr/bin:$(PATH)

.PHONY: help env vendor download prep data run status stale list figures test test-quick render submission public publish

help:             ## list the targets
	@grep -E '^[a-z0-9-]+:.*##' $(MAKEFILE_LIST) | sed -E 's/:[^#]*## /\t/'
env:              ## check packages, compiler, Python wfdb, Quarto
	Rscript tools/checks/check_env.R
vendor:           ## copy the frozen SPARK release (config.R: cfg$spark) into vendor/spark/
	Rscript tools/vendor_spark.R
download:         ## open datasets into data-raw/ (credentialed ones are fetched by hand: data-raw/README.md)
	Rscript tools/data/download.R
prep:             ## raw data (data-raw/) -> standard CSV recordings (data/)
	Rscript tools/data/prepare.R
data:             ## download + prep
	$(MAKE) download
	$(MAKE) prep
run:              ## every missing step, then the manuscript (pipeline.R)
	Rscript tools/run_all.R
status:           ## which steps are fresh, stale, missing
	Rscript tools/run_all.R --status
stale:            ## run only the steps that are stale or missing
	Rscript tools/run_all.R --update
list:             ## the steps, what each reads and writes, and which are still plans
	Rscript tools/run_all.R --list
figures:          ## regenerate the figures from results/
	Rscript analysis/outputs/18_figures.R
test-quick:       ## structure and unit checks (seconds)
	Rscript tests/run_tests.R --quick
test:             ## every suite
	Rscript tests/run_tests.R
render:           ## manuscript and supplement (HTML and PDF) into manuscript/render/
	quarto render manuscript
	cp manuscript/_site/manuscript.html manuscript/_site/manuscript.pdf manuscript/_site/supplementary.html manuscript/_site/supplementary.pdf manuscript/render/
submission: render ## every file for the journal, in manuscript/submission/: editable manuscript (docx), PDFs, figures, cover letter
	quarto render manuscript/manuscript.qmd --to docx
	mkdir -p manuscript/submission
	cp manuscript/_site/manuscript.docx manuscript/render/manuscript.pdf manuscript/render/supplementary.pdf manuscript/figures/fig[1-6]_*.pdf manuscript/submission/
	test ! -f manuscript/cover_letter.qmd || (quarto render manuscript/cover_letter.qmd && mv manuscript/cover_letter.docx manuscript/submission/)
public:           ## the public copy in ../SPARK-and-ICU-public, one commit per change (needs a committed tree; MSG="what changed")
	python -I tools/make_public.py --message "$(or $(MSG),Update the code, results and manuscript)"
publish:          ## public + push to the public repository (github.com/matcasti/SPARK-prognostic)
	python -I tools/make_public.py --message "$(or $(MSG),Update the code, results and manuscript)" --push
