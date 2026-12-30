CXX = g++
FLAGS = -O3 -march=native -w
WALK = run1_all_loops run2_long_loops run3_long_loops knot_sizes thick_line linking_loops linking_pairs linking_wilson white_noise
RELAX = relax ring_knots saw taut taut_knots
TESTS = rate_formula proof_window detector_curves detector_loops tree_law_sampling

all: $(addprefix bin/,$(WALK) $(RELAX) $(TESTS))
bin/%: src/%.cpp src/knot.h src/walk.h src/reduce.h | bin
	$(CXX) $(FLAGS) -o $@ $<
bin/%: src/relaxing_line/%.cpp src/reduce.h | bin
	$(CXX) $(FLAGS) -o $@ $<
bin/%: checks/%.cpp src/knot.h src/walk.h src/reduce.h | bin
	$(CXX) $(FLAGS) -Isrc -o $@ $<
bin figs:
	mkdir -p $@

# from data/ to the result files, and to numbers.tex, the file with the numbers that the paper reads in
numbers:
	cd scripts && python3 walker_numbers.py && python3 run3_numbers.py && python3 thick_numbers.py && python3 relax_tables.py && python3 numbers_tex.py
figures: | figs
	cd scripts && python3 figures.py
# compares every number in the text of the paper with the result files; PAPER is the folder with the LaTeX source
paper:
	cd scripts && python3 check_paper.py $(PAPER)
# the tests of Appendix B, in this order: formulas, programs, single steps of the proofs
checks: $(addprefix bin/,$(TESTS) white_noise)
	cd checks && python3 tree_law.py && ../bin/tree_law_sampling 20000000 && python3 identity_check.py && python3 wilson_check.py 200000
	bin/rate_formula 2000000 20
	cd checks && python3 check_by_enumeration.py && python3 two_windows_example.py && python3 unicycles.py && python3 inductance_box.py && python3 interlocked_grids.py && python3 white_noise_limit.py 6
	bin/detector_curves && bin/detector_loops 77 60
	cd checks && python3 proof_flips.py && python3 proof_decomposition.py && python3 proof_current.py && python3 proof_onepoint.py && python3 proof_onepoint_bound.py
	bin/proof_window 6 3000 3000 100
clean:
	rm -rf bin
.PHONY: all numbers figures paper checks clean
