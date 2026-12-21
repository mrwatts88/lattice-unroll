# Support filter: `--min-cc-points` and `--fill-max-step`

Two options for `lattice-unroll`. The first removes pieces of trace sitting on a winding without any lattice support
for being there. The second stops the hole filling from drawing a straight piece between two different sheets. They run after the solve, need no GPU, no new dependency and no extra data, and add a few seconds.

```bash
# instead of --max-spread 5 on a crushed scroll
uv run lattice-unroll stores/PHerc0483B axis.json 9400 9560 out \
    --w-cross 8 --w-near 4 --split-rounds 2 --tail-rel 0.0005 --row-step 20 --col-step 20 \
    --max-spread 8 --min-cc-points 500 --fill-max-step 40

# or on a finished run, without solving again (add the same --cache FILE to both runs)
uv run lattice-unroll stores/PHerc0483B axis.json 9400 9560 out2 --from-wind out/wind.npz \
    --row-step 20 --col-step 20 --max-spread 8 --min-cc-points 500 --fill-max-step 40
```

**In short:** on nine bands of three scrolls, covered withheld tracks that are not on one surface fall by 24 to 46 % against
`--max-spread 5`, at about the same surface coverage or a little more. Filtering harder with `--max-spread 3` lowers that error less
and loses surface. A check on the 18 published letters, with its rule set beforehand,
was not met: 13 lie within 3 voxels of a surface before and 11 after, a difference as small as the noise of the output grid.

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

`--fill` closes holes of up to 2 nodes by a straight line. Where the two ends of a hole lie on different sheets that
line cuts across everything between them. `--fill-max-step 40` leaves such a hole open: 40 voxels per node is twice the
grid step.

`--min-cc-traces 2` is a milder variant that only asks for one crossing. The winding numbers themselves are not changed.

## Results

Four bands of 160 slices on three scrolls, same solve, same scripts. "Before" is `--max-spread 5`, the README setting
for crushed scrolls. "Filter harder" is `--max-spread 3`, the obvious alternative without this option. "After" is
`--max-spread 8 --min-cc-points 500 --fill-max-step 40`, and the row above it leaves out the fill limit.

| Band | Setting | Surface nodes | Withheld points on a surface | Withheld tracks on exactly one surface | Covered tracks not on one surface | Jumps | Loose islets | Long chords |
|---|---|---|---|---|---|---|---|---|
| PHerc. 0483B z 9900 to 10060 (crushed, used for development) | before | 187,591 | 50.1 % | 18.6 % | 5.8 % | 11.1 % | 1,301 | 718 |
|  | filter harder | 103,711 | 28.5 % | 9.4 % | 4.4 % | 9.2 % | 1,030 | - |
|  | support filter only | 205,751 | 58.9 % | 22.1 % | 4.5 % | 10.1 % | 55 | 603 |
|  | **after** | 203,802 | 57.4 % | 21.3 % | 4.0 % | 9.0 % | 116 | 92 |
| PHerc. 0483B z 9400 to 9560 (crushed) | before | 225,882 | 49.6 % | 17.6 % | 9.3 % | 10.7 % | 1,090 | 473 |
|  | filter harder | 188,420 | 40.3 % | 13.7 % | 7.2 % | 8.4 % | 906 | - |
|  | support filter only | 204,848 | 51.5 % | 16.6 % | 5.3 % | 6.9 % | 127 | 339 |
|  | **after** | 202,975 | 50.1 % | 16.0 % | 5.1 % | 6.1 % | 227 | 123 |
| PHerc. 0175A z 8120 to 8280 (clean) | before | 368,786 | 73.6 % | 48.2 % | 5.2 % | 6.6 % | 241 | 910 |
|  | filter harder | 315,120 | 60.7 % | 37.6 % | 4.4 % | 6.5 % | 557 | - |
|  | support filter only | 370,944 | 75.9 % | 48.9 % | 4.0 % | 5.7 % | 37 | 1,171 |
|  | **after** | 369,206 | 74.7 % | 48.1 % | 3.8 % | 5.3 % | 64 | 137 |
| PHerc. 0343 z 10720 to 10880 (First Letters scroll) | before | 265,559 | 65.8 % | 33.0 % | 5.8 % | 6.9 % | 360 | 291 |
|  | filter harder | 208,579 | 53.7 % | 25.9 % | 5.0 % | 6.8 % | 635 | - |
|  | support filter only | 280,128 | 72.1 % | 34.9 % | 4.6 % | 5.7 % | 36 | 400 |
|  | **after** | 278,485 | 71.0 % | 34.1 % | 4.4 % | 4.9 % | 68 | 65 |

- **Withheld tracks**: `lattice-check --tol 6`, unchanged, on the one in ten tracks the solver never read
  (89,130 tracks in all). "Covered tracks not on one surface" is 1 - `one_given_covered`: lower is better.
- **Jumps**: neighbouring rows of the mesh (20 slices apart, same column) that move more than 20 voxels sideways, about
  one sheet gap. This looks only at the mesh, not at the tracks. The limit was fixed before measuring.
- **Loose islets**: connected patches of fewer than 10 nodes.
- **Long chords**: neighbouring nodes of one row more than 100 voxels apart, the long straight strokes in the pictures.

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

## Check on unseen data: PHerc. 0343, z 10100 to 10840

These five bands hold the centres of all 18 published letters. The settings and the pass rule were written down before the
data was fetched: at least as many letters within 3 voxels as before, more withheld points on a surface, fewer covered
tracks off one surface, on the mean of the five bands. **It did not pass**, because of the letters.

| Band | Setting | Withheld points on a surface | Withheld tracks on exactly one surface | Covered tracks not on one surface |
|---|---|---|---|---|
| z 10100 to 10260 | before | 64.8 % | 27.6 % | 8.0 % |
|  | filter harder | 58.5 % | 23.7 % | 6.5 % |
|  | **after** | 64.0 % | 25.4 % | 4.6 % |
| z 10240 to 10400 | before | 67.1 % | 30.2 % | 7.8 % |
|  | filter harder | 61.2 % | 26.1 % | 6.4 % |
|  | **after** | 66.5 % | 27.9 % | 4.2 % |
| z 10380 to 10540 | before | 66.8 % | 30.4 % | 7.4 % |
|  | filter harder | 59.0 % | 25.0 % | 6.3 % |
|  | **after** | 66.9 % | 29.1 % | 5.0 % |
| z 10520 to 10680 | before | 71.8 % | 36.1 % | 6.5 % |
|  | filter harder | 59.3 % | 28.8 % | 5.3 % |
|  | **after** | 71.6 % | 34.2 % | 3.6 % |
| z 10660 to 10840 (partly seen before) | before | 65.2 % | 33.9 % | 6.4 % |
|  | filter harder | 53.8 % | 27.1 % | 5.3 % |
|  | **after** | 68.6 % | 34.6 % | 4.1 % |
| mean of the four unseen bands | before | 67.6 % | 31.1 % | 7.4 % |
|  | filter harder | 59.5 % | 25.9 % | 6.1 % |
|  | **after** | 67.2 % | 29.1 % | 4.4 % |

- **Error**: clearly lower on every band. This is the part of the result that carries over.
- **Coverage**: about the same, not higher, on the four bands never used before. The gain in the first table does not
  carry over to them, and fewer tracks lie on exactly one surface. Filtering harder is worse than the new
  setting on all three columns.
- **Letters**: 13 of 18 within 3 voxels before, 11 after. Both letters that crossed the limit stay on the same winding
  with whole surface around them (3.2 and 3.1 voxels). A check made afterwards: changing only the column step of the
  output grid, between 19.4 and 20.4 voxels, moves the count between 13 and 15 before and between 11 and 15
  after. Over six such grids the totals are 83 and 83. So the letters show no measurable difference, for better or worse.

One whole winding through that range, about 46 by 6 mm, on the sheet of the published letters: CT at 17.28 um, mean of 7 voxels across the
sheet, the same solve and the same rendering above and below. Dark blue is no surface. The fibres run on across the
winding in both. The new setting closes part of the crack at the left and leaves more of the crushed stretch at the upper
right open: 89.7 % of the winding covered before, 87.8 % after.

![One winding of PHerc. 0343 with papyrus fibres, before above and after below](min_cc_papyrus_0343.png)

## Limits

- The five bands were solved one by one, 160 to 180 slices each, for lack of memory. This is not a test of one long band.
- On the crushed PHerc. 0483B z 9400 to 9560 band the setting is stricter, not better everywhere: fewer tracks lie on
  exactly one surface than before (16.0 % against 17.6 %). Tracks longer than 1,000 voxels gain (20.9 % against 18.7 %).
  On the clean PHerc. 0175A that share does not move (48.1 % against 48.2 %).
- At an unchanged `--max-spread 5`, adding the filter lowers the share of tracks on exactly one surface on all four
  bands (by 1.0 to 3.1 points). Use it together with a relaxed `--max-spread`.
- Tracks longer than 1,000 voxels lie on one surface more often on all four bands, but of the covered ones a slightly
  smaller part does on PHerc. 0175A (76.4 % against 78.8 %) and PHerc. 0343 (82.1 % against 84.1 %).
- `--fill-max-step` is a trade: against the support filter alone it gives up about a point of coverage for fewer jumps
  and chords, and it leaves more small islets. A few straight pieces remain. It acts directly on what the jump and
  chord columns count, so for this option the withheld tracks are the fairer judge.
- It also adds some long chords of its own. On PHerc. 0483B z 9900 to 10060 they go from 718 to 92, but 65 of the 92 have no
  close counterpart in the original. One is easy to see at z 9980: near x 5110, y 4198 a winding turns into a V and jumps
  182 voxels across empty space. `--max-spread 8` keeps two badly placed cells there that `--max-spread 5` takes out, and
  `--fill-max-step` does not see it, because it checks holes and these cells are neighbours.
- It removes unsupported pieces. It does not repair a well-supported sheet that took the wrong winding, and some jumps
  remain near the cores.
- The four bands of the first table use a constant axis. PHerc. 0483B z 9900 to 10060 was used while
  developing. The other bands were scored more than once, so they are not a fresh blind test.
- The withheld tracks come from the same tracer as the input. They show consistency, not truth. No ink
  model was run here.

## Compatibility

All options are off by default, and then the exported surfaces are byte-identical to version `4394516`. `wind.npz` gains two
arrays (`w_near`, `atom_cuts`) so that `--from-wind` gives the same surfaces as the full run. With a `wind.npz` from an
older version the filter still works, prints a warning, and needs `--w-near 4` if the solve used it.

Tests: `uv run python tests/test_min_cc.py`
