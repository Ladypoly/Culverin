# Fracture

Breaks a triangle mesh into shards. No Python, no Jolt.

1. `Prepare.cpp` makes any triangle soup closed: joins equal and nearly equal points, turns
   triangles the same way round, gives open parts a wall or fills their holes.
2. `Parts.cpp` takes limbs off where a thin section meets a thick one. The solid is sliced in
   9 to 12 directions; a joint is a section that stays even to one side, widens to the other,
   and is clearly smaller than every section through the points behind it. The last test is
   what tells a table leg from a bend in a pipe.
3. `Fracture.cpp` spreads the pieces over the parts by volume, cuts each part into Voronoi
   cells, and lists what holds the shards together.

Closed by construction: every sign and every cut point is computed from the same bits on both
sides of an edge. Any set of triangles that uses each edge as often one way as the other stays
that way after a cut. That needs IEEE arithmetic, so this folder is compiled without
`-ffast-math` and without contraction.
