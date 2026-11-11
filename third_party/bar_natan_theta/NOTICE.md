# Theta_numeric.sage — provenance and permission

`Theta_numeric.sage` is our numeric variant (Werner Alois Stanggassinger with Claude Code (Anthropic)) of `Theta.sage`, the Sage
implementation of the knot invariant Θ = (Δ, θ) by Dror Bar-Natan and Roland van der Veen (arXiv:2509.18456;
Sage code: https://www.rolandvdv.nl/Theta/, paper and files: http://drorbn.net/Theta). Following the Implementation section of their
paper, the symbolic inversion over Q(t1, t2) is replaced by three rational matrix inversions at a rational point (default
t1 = 22/7, t2 = 21/13). The matrix set-up is theirs; since 3 November 2026 it adds the three entries per crossing (`+=`, as in
`Theta.m`) instead of assigning them.

Permission: asked on 4 November 2026; Roland van der Veen answered on 11 November 2026 (Dror Bar-Natan in copy):
"Yes you are free to use the Theta code that I posted."

Licence: our changes are GPL-3.0-or-later like the rest of this repository; the parts taken from `Theta.sage` remain the work of
Bar-Natan and van der Veen and are used with the permission above. `Theta.sage` itself is not shipped here; for the symbolic
route (`THETA_SYMBOLIC=1`) download it from the address above into this folder.

The same file (md5 072ea489488a…) is part of the Zenodo deposit https://doi.org/10.5281/zenodo.23856098 (folder `code/`).
