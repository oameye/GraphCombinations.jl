JULIA:=julia

default: help

setup:
	${JULIA} -e 'import Pkg; Pkg.add(["JuliaFormatter", "Changelog", "LiveServer"])'

format:
	${JULIA} -e 'using JuliaFormatter; format(".")'

servedocs:
	${JULIA} --project=docs -e 'using LiveServer; LiveServer.servedocs()'

test:
	${JULIA} --project -e 'using Pkg; Pkg.resolve(); Pkg.test()'

docs:
	${JULIA} --project=docs -e 'using Pkg; Pkg.develop(PackageSpec(path=pwd())); Pkg.instantiate()'
	${JULIA} --project=docs docs/make.jl

benchmarks:
	${JULIA} --project=benchmarks -e 'using Pkg; Pkg.develop(PackageSpec(path=pwd())); Pkg.instantiate()'
	${JULIA} --project=benchmarks benchmarks/runbenchmarks.jl

# TrimTrace develops this checkout into its own environment, so parallel worktrees do not
# trace each other's package.
trim:
	${JULIA} --project=build/trimtrace-env -e 'using Pkg; Pkg.add(name="TrimTrace", version="1"); Pkg.develop(path=".")'
	${JULIA} --project=build/trimtrace-env -e 'using TrimTrace, GraphCombinations; \
	    project = pkgdir(GraphCombinations); calls = "test/trim/public_calls.jl"; \
	    r = record_and_check(GraphCombinations; allow = String[], test_project = project, test_file = calls, workdir = mkpath("build/trimtrace")); \
	    display(r); passed(r) || exit(1)'

all: setup format test docs 

help:
	@echo "The following make commands are available:"
	@echo " - make setup: install the dependencies for make command"
	@echo " - make format: format codes with JuliaFormatter"
	@echo " - make test: run the tests"
	@echo " - make trim: compile the public calls of test/trim/public_calls.jl with --trim=safe"
	@echo " - make docs: instantiate and build the documentation"
	@echo " - make servedocs: serve the documentation locally"
	@echo " - make all: run every commands in the above order"

.PHONY: default setup format test trim docs servedocs benchmarks all help