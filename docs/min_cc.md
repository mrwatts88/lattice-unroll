# Support filter: `--min-cc-points`

An option for `lattice-unroll` that removes pieces of trace sitting on a winding without any lattice support for
being there. It runs after the solve, needs no GPU, no new dependency and no extra data, and adds a few seconds.

```bash
# instead of --max-spread 5 on a crushed scroll
uv run lattice-unroll stores/PHerc0483B axis.json 9400 9560 out \
    --w-cross 8 --w-near 4 --split-rounds 2 --tail-rel 0.0005 --row-step 20 --col-step 20 \
    --max-spread 8 --min-cc-points 500

# or on a finished run, without solving again (add the same --cache FILE to both runs)
uv run lattice-unroll stores/PHerc0483B axis.json 9400 9560 out2 --from-wind out/wind.npz \
    --row-step 20 --col-step 20 --max-spread 8 --min-cc-points 500
```

## The problem

The solver gives every trace a winding from two kinds of votes: crossings ("same sheet") and rays going outward
("one sheet further out"). In crushed papyrus many short traces are tied to the rest by rays alone. They still get a
number, and then they do two kinds of harm in the exported surface: they become loose shards in the rubble, and where
they share a grid cell with a good sheet they pull it off, so `--max-spread` has to throw the whole cell away.

## What the filter does

It keeps only the crossings whose two traces ended on the **same** winding, takes the connected components of that
graph, and drops components with fewer than `--min-cc-points` points before the surfaces are built. A real sheet is a
woven patch of thousands of points. A stray belongs to a component far smaller than that. With the strays gone the cells they spoiled
are clean, so `--max-spread` can be relaxed from 5 to 8.

`--min-cc-traces 2` is a milder variant that only asks for one crossing. The winding numbers themselves are not changed.

## Results

Four bands of 160 slices on three scrolls, same solve, same scripts. "Before" is `--max-spread 5`, the README setting
for crushed scrolls. "Filter harder" is `--max-spread 3`, the obvious alternative without this option. "After" is
`--max-spread 8 --min-cc-points 500`.

| Band | Setting | Surface nodes | Withheld points on a surface | Withheld tracks on exactly one surface | Covered tracks not on one surface | Jumps | Loose islets |
|---|---|---|---|---|---|---|---|
| PHerc. 0483B z 9900 to 10060 (crushed, used for development) | before | 187,591 | 50.1 % | 18.6 % | 5.8 % | 11.1 % | 1,301 |
|  | filter harder | 103,711 | 28.5 % | 9.4 % | 4.4 % | 9.2 % | 1,030 |
|  | **after** | 205,751 | 58.9 % | 22.1 % | 4.5 % | 10.1 % | 55 |
| PHerc. 0483B z 9400 to 9560 (crushed) | before | 225,882 | 49.6 % | 17.6 % | 9.3 % | 10.7 % | 1,090 |
|  | filter harder | 188,420 | 40.3 % | 13.7 % | 7.2 % | 8.4 % | 906 |
|  | **after** | 204,848 | 51.5 % | 16.6 % | 5.3 % | 6.9 % | 127 |
| PHerc. 0175A z 8120 to 8280 (clean) | before | 368,786 | 73.6 % | 48.2 % | 5.2 % | 6.6 % | 241 |
|  | filter harder | 315,120 | 60.7 % | 37.6 % | 4.4 % | 6.5 % | 557 |
|  | **after** | 370,944 | 75.9 % | 48.9 % | 4.0 % | 5.7 % | 37 |
| PHerc. 0343 z 10720 to 10880 (First Letters scroll) | before | 265,559 | 65.8 % | 33.0 % | 5.8 % | 6.9 % | 360 |
|  | filter harder | 208,579 | 53.7 % | 25.9 % | 5.0 % | 6.8 % | 635 |
|  | **after** | 280,128 | 72.1 % | 34.9 % | 4.6 % | 5.7 % | 36 |

- **Withheld tracks**: `lattice-check --tol 6`, unchanged, on the one in ten tracks the solver never read
  (89,130 tracks in all). "Covered tracks not on one surface" is 1 - `one_given_covered`: lower is better.
- **Jumps**: neighbouring rows of the mesh (20 slices apart, same column) that move more than 20 voxels sideways, about
  one sheet gap. This looks only at the mesh, not at the tracks. The limit was fixed before measuring.
- **Loose islets**: connected patches of fewer than 10 nodes.

### Same window on every scroll

Grey is every traced sheet, each colour one surface. The window is 1,500 by 1,500 voxels around the median trace point
of each slice, chosen by that rule and not by eye. Left before, middle filter harder, right after. The gain is plain on
the crushed scroll. On the clean PHerc. 0175A there is little to remove and the pictures are nearly the same.

**PHerc. 0483B, z 9980** (crushed, used for development)

![PHerc0483B at z 9980: before, filter harder, after](min_cc_0483B_z9980.png)

**PHerc. 0483B, z 9476** (crushed)

![PHerc0483B at z 9476: before, filter harder, after](min_cc_0483B_z9476.png)

**PHerc. 0175A, z 8196** (clean)

![PHerc0175A at z 8196: before, filter harder, after](min_cc_0175A_z8196.png)

**PHerc. 0343, z 10796** (First Letters scroll)

![PHerc0343 at z 10796: before, filter harder, after](min_cc_0343_z10796.png)

## Limits

- On the crushed PHerc. 0483B z 9400 to 9560 band the setting is stricter, not better everywhere: fewer tracks lie on
  exactly one surface than before (see the table). The loss is in tracks shorter than 100 voxels; longer ones gain.
- At an unchanged `--max-spread 5`, adding the filter lowers the share of tracks on exactly one surface on all four
  bands (by 1.0 to 3.1 points). Use it together with a relaxed `--max-spread`.
- On the clean PHerc. 0175A, tracks longer than 1,000 voxels that are covered lie on one surface slightly less often
  (75.0 % against 78.8 %, 608 tracks), although more of them do so in total (20.7 % against 18.9 %).
- Relaxing `--max-spread` to 8 also lets in a few pieces that cut straight across sheets, for example at the lower left of
  the PHerc. 0483B z 9980 picture. Jumps are still rarer than before overall. On this scroll `--max-spread 5` with the filter makes them rarer still.
- It removes unsupported pieces. It does not repair a well-supported sheet that took the wrong winding, and some jumps
  remain near the cores.
- Tested on 160-slice bands with a constant axis, not on a 1,800-slice band. PHerc. 0483B z 9900 to 10060 was used while
  developing. The other bands were scored more than once, so they are not a fresh blind test.
- The withheld tracks come from the same tracer as the input. They show consistency, not truth. No ink was read here.

## Compatibility

Both options are off by default, and then the exported surfaces are byte-identical to version `4394516`. `wind.npz` gains two
arrays (`w_near`, `atom_cuts`) so that `--from-wind` gives the same surfaces as the full run. With a `wind.npz` from an
older version the filter still works, prints a warning, and needs `--w-near 4` if the solve used it.

Tests: `uv run python tests/test_min_cc.py`
