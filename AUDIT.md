# Computational audit

## Scope of the check

The paper proves the geometric reductions. The programs below settle the resulting finite cases. Counting sections only gives a necessary condition. An assembly passing every cut still needs its exact rank test.

| Program | Record | What to check |
| --- | --- | --- |
| verify_surface.py | result24.json | The witness has 25 vertices, 48 edges and 24 faces. The links are circles. The signed dual graph supplies an inconsistent closed walk. |
| orbit.py | faces24.json and independent24.json | The two coordinate lists lie in one orbit. |
| enumerate_box.py | box_result.json | There are 16,777,215 nonzero binary cycles in the 1 by 1 by 2 by 2 box. The test of rational independence reaches 161,537 of weight at most 24. Exactly 64 pass, all of weight 24 and in one orbit. |
| residual_box.py | residual_result.json | At size 22 in the 1 by 2 by 2 by 2 box, 78 curves give 26,264 assemblies. None passes all required tests. |
| equality.py | equality_result.json | At size 24 in the six remaining boxes the numbers passing the cuts are 640, 0, 0, 0, 8,080 and 12,800 in paper order. None has rationally independent boundary columns. |
| odd.py | odd_result.json | In the four remaining boxes, 450,874 assemblies give 53,768 cases passing the cuts. Every one contains a binary dependence. |

## Independent checks

Two other Codex sessions checked the odd-prime reduction on the preceding manuscript version and implemented the last search independently, one in JavaScript and one in Python. Both recovered the following counts, also recovered by the distributed program. The manuscript was then typeset again with figures and editorial changes. The separate reviews apply to the mathematical argument and the counts, not to the exact final PDF bytes.

| Box | Assembled | Pass all cuts | Independent over the binary field |
| --- | ---: | ---: | ---: |
| 1111 | 1,439 | 1,379 | 0 |
| 1112 | 30,090 | 29,817 | 0 |
| 1122 | 124,180 | 18,532 | 0 |
| 1222 | 295,165 | 4,040 | 0 |

The public program tests binary independence on the original four-dimensional columns. Both comparison implementations instead eliminated the vertical coefficients. The projected sum of horizontal boundaries has to vanish. At each cut the boundary of the partial horizontal sum has to vanish off the chosen band. These equations determine the vertical coefficients. The equations on vertical edges then follow from the boundary of a boundary being zero. This comparison tests the elimination and the enumerators. It does not remove their shared reliance on the geometric lemmas.

## Limits and useful negative cases

The earlier 28-face family is retained as faces28.json for comparison. Its existence alone does not prove minimality. Truncating the search at width two without the width-three argument would omit equality cases. Treating a four-edge section as impossible in an arbitrary complex would also be an error. The cap argument needs a minimal support on rationally independent columns.

A rank drop at an odd prime through size 24 would have to occur on binary independent columns, since the equality orbit for even torsion has index two. That is why the last search uses binary rank, with no list of odd primes. This implication cannot be assumed for larger supports.
