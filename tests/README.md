Hierarchy of Correctness
========================

RichDEM uses a few different methodologies to establish the correctness of its
algorithms and implementations. In the simplest cases, correctness is
established via inspection of the code. In the most complicated cases, the
output of a simpler algorithm whose correctness can be more easily established
is compared against the output of a more complex algorithm.

The following describes how the correctness of each algorithm is established.

* `flow_accumulation_from_d8()`: Correctness is established via inspection and
                                 hand-made tests in `tests/flow_accum`.

* `parallel_d8_accum.exe`: Correctness is established via comparison against
                           `flow_accumulation_from_d8()`.
                           See `programs/test_programs.py`.
