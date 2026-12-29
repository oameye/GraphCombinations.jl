JULIA ?= julia
DOCUMENTER_LITERATE_WORKERS ?= 4
SHELL := /bin/bash
comma := ,
empty :=
space := $(empty) $(empty)

# Every file in test/quality/ is a CI quality gate.
QUALITY := $(basename $(notdir $(wildcard test/quality/*.jl)))
ifeq ($(QUALITY),)
$(error no gate files found in test/quality/)
endif

default: help

setup:
	${JULIA} -e 'import Pkg; Pkg.add(["JuliaFormatter", "Changelog", "LiveServer"])'

format:
	${JULIA} -e 'using JuliaFormatter; format(".")'

servedocs:
	DOCUMENTER_LITERATE_WORKERS=${DOCUMENTER_LITERATE_WORKERS} ${JULIA} --project=docs docs/make_md_examples.jl
	${JULIA} --project=docs -e 'using LiveServer; LiveServer.servedocs(skip_files=[joinpath("docs", "src", "changelog.md")])'

changelog:
	${JULIA} -e 'using Changelog; Changelog.generate(Changelog.CommonMark(), "Changelog.md"; repo = "oameye/GraphCombinations.jl")'

test:
	${JULIA} --project -e 'using Pkg; Pkg.resolve(); Pkg.test()'

# One gate: `make quality/jet`. CI runs each gate this way.
quality/%:
	@echo "== $*"
	${JULIA} --project=test/quality -e 'using Pkg; Pkg.instantiate()'
	${JULIA} --project=test/quality test/quality/$*.jl

quality:
	@set -e; for f in $(QUALITY); do $(MAKE) --no-print-directory quality/$$f; done

gates:
	@echo 'quality=[$(subst $(space),$(comma),$(patsubst %,"%",$(QUALITY)))]'

docs:
	${JULIA} --project=docs -e 'using Pkg; Pkg.develop(PackageSpec(path=pwd())); Pkg.instantiate()'
	DOCUMENTER_LITERATE_WORKERS=${DOCUMENTER_LITERATE_WORKERS} ${JULIA} --project=docs docs/make.jl

benchmarks:
	${JULIA} --project=benchmarks -e 'using Pkg; Pkg.develop(PackageSpec(path=pwd())); Pkg.instantiate()'
	${JULIA} --project=benchmarks benchmarks/runbenchmarks.jl

benchmark:
	${JULIA} --project=benchmarks -e 'using Pkg; Pkg.instantiate()'
	${JULIA} --project=benchmarks --threads=2 --gcthreads=1 benchmarks/run.jl

# TrimTrace develops this checkout into its own environment, so parallel worktrees do not
# trace each other's package.
trim:
	${JULIA} --project=build/trimtrace-env -e 'using Pkg; Pkg.add(name="TrimTrace", version="1"); Pkg.develop(path=".")'
	${JULIA} --project=build/trimtrace-env -e 'using TrimTrace, GraphCombinations; \
	    project = pkgdir(GraphCombinations); calls = "test/trim/public_calls.jl"; \
	    r = record_and_check(GraphCombinations; allow = String[], test_project = project, test_file = calls, workdir = mkpath("build/trimtrace")); \
	    display(r); passed(r) || exit(1)'

cabi:
	${JULIA} --project=build/juliac-env -e 'using Pkg; Pkg.add(name="JuliaC", version="0.3")'
	${JULIA} --project=build/juliac-env -e 'using JuliaC; \
	    img = ImageRecipe(file="cabi", output_type="--output-lib", trim_mode="safe", add_ccallables=true, verbose=true); \
	    compile_products(img); \
	    link = LinkRecipe(image_recipe=img, outname="build/cabi/libgraphcombinations", rpath=JuliaC.RPATH_BUNDLE); \
	    link_products(link); \
	    bun = BundleRecipe(link_recipe=link, output_dir="build/cabi"); \
	    bundle_products(bun)'
	cc -O2 -Wall -Werror -Icabi/include cabi/test/smoke.c -Lbuild/cabi/lib -lgraphcombinations -Wl,-rpath,'$$ORIGIN/lib' -lm -o build/cabi/smoke
	./build/cabi/smoke

lean:
	cd verification/lean && lake build && lake env leanchecker && lake env lean CheckAxioms.lean

all: setup format test quality docs

help:
	@echo "The following make commands are available:"
	@echo " - make setup: install the dependencies for make command"
	@echo " - make format: format codes with JuliaFormatter"
	@echo " - make changelog: format Changelog.md with Changelog.jl"
	@echo " - make test: run the tests"
	@echo " - make quality: run all quality gates in test/quality/ (one: make quality/<name>)"
	@echo " - make gates: print quality gates as a JSON array for CI"
	@echo " - make benchmark: run benchmarks and compare against the previous saved run"
	@echo " - make trim: compile the public calls of test/trim/public_calls.jl with --trim=safe"
	@echo " - make cabi: build libgraphcombinations.so with --trim=safe and run cabi/test/smoke.c"
	@echo " - make lean: build and audit the Lean 4 verification suite in verification/lean/"
	@echo " - make docs: instantiate and build the documentation"
	@echo " - make servedocs: serve the documentation locally"
	@echo " - make all: run every commands in the above order"

.PHONY: default setup format changelog test quality gates trim cabi lean docs servedocs benchmark benchmarks all help
