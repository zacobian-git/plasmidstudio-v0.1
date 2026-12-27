"""Development tools: validators and generators, not part of the engine.

A package rather than loose scripts so that one tool can import another
without path juggling -- build_enzyme_table reuses the REBASE parser that
validate_enzymes already got right, including the two details of the
bionet format that were got wrong first (see read_bionet_text).

Nothing here is imported by ``plasmid`` or ``app``.
"""
