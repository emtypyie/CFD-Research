Put the source model here as `agamenonfinal.stl` (not committed: 71 MB).

It is the Blender export: Z up, face toward +Y, closing volume inside the cavity,
1.28 m tall as exported. `python -m agamemnon_cfd prep` scales it to 0.75 m and
splits it into the body / crest / spine patches.

Or point to it elsewhere: `AGAMEMNON_STL=/path/to/file.stl python -m agamemnon_cfd prep`.
