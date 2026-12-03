# Contributing to acbeam

## Adding a beamforming method

Each method is a single function in `src/+acbeam/+algorithms/` that owns its own
computation loop. The library provides the pieces that every method needs, so
a new method only writes its mathematics.

| Building block | What it does |
|---|---|
| `acbeam.utils.outputPath` | Output folder and canonical file name (`<run>/<METHOD>/<METHOD>_...mat`) |
| `acbeam.io.Checkpoint` | File allocation, partial writes, resume from the last saved index, empty/corrupt file recovery, parameter check (`meta`) |
| `acbeam.csm.load` / `acbeam.csm.build` | CSM as a matfile, read in frequency slices |
| `acbeam.csm.preprocess` | Coherence weighting, diagonal removal and hard-wall correction, as set in `cfg.proc` |
| `acbeam.utils.resolveDevice` / `acbeam.utils.to_device` | GPU check with CPU fallback, array transfer |
| `acbeam.steering.monopole` / `acbeam.steering.dipole` | Steering vectors for a batch of frequencies (`frequency=`) |
| `acbeam.array.psf` | Point spread function |

### Per-frequency methods (CBF-like)

Copy `src/+acbeam/+algorithms/cbf.m`, which is the reference implementation, and
change:

1. the method label (`"CBF"`) in `outputPath`, `buildMeta` and the messages;
2. the steering vector inside the loop;
3. the two kernel lines (`CH = ...; b_k = ...`).

`acbeam.algorithms.dbf` is an example obtained this way. Method-specific
parameters that change the result (e.g. `dipole_axis`) go into the fifth
argument of `acbeam.io.Checkpoint.buildMeta`, so that resuming a file computed
with other values recomputes it instead of mixing results.

If the method needs the CSM with its diagonal, or another weighting, call the
individual steps (`acbeam.csm.diagRemove`, `acbeam.csm.coherenceWeighting`)
instead of `acbeam.csm.preprocess`.

### Methods with other outputs or other loops

`acbeam.io.Checkpoint` is not tied to `b` or to frequency:

```matlab
ck = acbeam.io.Checkpoint(savePath, startFrom=startFrom, caller=caller, meta=meta);
ck.declare("b",           [Ny Nx Nf],   class="single", complex=true,  progressDim=3);
ck.declare("orientation", [Ny Nx 3 Nf], class="single", complex=false, progressDim=4);
k0 = ck.prepare(Nf);
if ck.isDone, return; end
if ck.isFresh, ck.init(fvec=fvec, mesh=mesh, z=cfg.mesh.z); end
...
ck.write(kb:k_end, b=b_k, orientation=o_k);
...
ck.finalize();
```

- `mode="batch"` (default): every `write` is kept, and an interrupted run
  resumes from `latestFreqIdx + 1`.
- `mode="final"`: the file is written as `<name>.partial.mat` and only renamed
  by `finalize()`. Use it when partial results are meaningless (e.g.
  estimates coupled across all frequencies). An interrupted run restarts.

### File contract

Every output file contains the declared outputs, the static variables passed
to `init` (at least `fvec`, `mesh`, `z`), `latestFreqIdx` and `meta`
(`method`, `schema`, `params`). `acbeam.results.map` and
`acbeam.results.spectrum` read `b`, `fvec`, `mesh` and `PSF`; add the method
label to their `options.method` list when the output is a source map.

### Tests

Add a case to `tests/test_checkpoint.m` (or a new suite) that compares the
method with a direct computation on a small synthetic CSM and checks resume
and idempotency.
