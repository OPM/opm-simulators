# Transmissibility dropping for GPU ILU0 and DILU

GPU ISTL can sparsify the reservoir graph before factorization with the
`opmilu0` and `dilu` preconditioners. Set `transmissibility_drop_fraction`
in the GPU solver JSON.
For example, this is the preconditioner section for 50% dropping with ILU0.

```json
{
  "preconditioner": {
    "type": "opmilu0",
    "transmissibility_drop_fraction": 0.5
  }
}
```

The same options can be set in the `finesmoother` section of a GPU CPR
preconditioner by selecting `opmilu0` or `dilu` as the fine smoother.

The fraction must be finite and between zero and one. Omitting the option
or setting it to zero uses the existing preconditioner without dropping.
Each MPI rank ranks its eligible undirected connections by transmissibility
and drops the weakest `floor(transmissibility_drop_fraction * eligible_connections)` pairs.
Equal weights are ordered by local row and column index. A pair is ranked
by the larger directional weight. Both matrix blocks in a dropped pair
are omitted. Diagonal blocks, couplings outside the reservoir stencil and
pairs identified as sharing a well at setup are retained. The graph must
be structurally symmetric for positive fractions.

The preconditioner selects the pattern when it is constructed and reuses it
until the next construction. Updates read the current Jacobian values
from the device. The Jacobian used by the Krylov operator and the right-hand
side are unchanged. Dropping changes the preconditioner and may change solver
iteration counts and runtime. The choice of fraction depends on the model
and MPI partition.
