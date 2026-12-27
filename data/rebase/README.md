# REBASE downloads

The raw files `plasmid/enzymes_rebase.py` is built from, kept here so the
build can be reproduced and the generated table checked against its
source. Nothing imports them at runtime: the program works from the
checked-in table alone.

All are REBASE version 612, dated 30 Nov 2026.

| file | bytes | what it carries | used by the build |
|---|---|---|---|
| `bionet.612` | 253,917 | names, recognition sites, cut positions | yes |
| `withrefm.612` | 4,421,620 | suppliers, source organism, isoschizomers | yes |
| `msbuffmoretabs.txt` | 72,310 | recommended buffer, methylation verdicts | yes |
| `staract.612` | 23,890 | enzymes with observed star activity | yes |
| `withref.612` | 1,334,186 | superseded by `withrefm` | no |
| `withref_neb.612` | 126,958 | superseded by `withrefm` | no |

The last two are kept only because they were surveyed while deciding
which reference format to use. `withrefm` has the same content plus
full isoschizomer lists, so it replaced both. They can be deleted
without affecting the build.

## Rebuilding

    python3 tools/build_enzyme_table.py data/rebase/bionet.612 \
        --with-references data/rebase/withrefm.612 \
        --with-buffers data/rebase/msbuffmoretabs.txt \
        --with-star data/rebase/staract.612 \
        -o plasmid/enzymes_rebase.py

## Where they came from

REBASE serves over plain HTTP; HTTPS resets the connection.

    http://rebase.neb.com/rebase/link_bionet
    http://rebase.neb.com/rebase/link_withrefm
    http://rebase.neb.com/rebase/link_staract
    http://rebase.neb.com/rebase/msbuffmoretabs.txt

`msbuffmoretabs.txt` is not on REBASE's "Monthly Formats" index, which
lists the others. The index is not the whole of what REBASE publishes.

## Copyright and citation

These files are REBASE's, not this project's. Each carries its own
notice:

> REBASE, The Restriction Enzyme Database   http://rebase.neb.com
> Copyright (c)  Dr. Richard J. Roberts, 2024.   All rights reserved.

REBASE is distributed free of charge to the scientific community and
asks to be cited:

> Roberts RJ, Vincze T, Posfai J, Macelis D.
> REBASE -- a database for DNA restriction and modification: enzymes,
> genes and genomes. Nucleic Acids Research.
> http://rebase.neb.com

They are redistributed here unmodified, with their notices intact. If
you are putting this project to a use REBASE's terms do not cover,
check with them rather than relying on this directory existing.
