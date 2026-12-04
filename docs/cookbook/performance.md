# Performance: which kernel to call

Measured choices for a caller that sweeps faces (plan step 6.4); the tables are in
[Performance](../reference/performance).

**Know your width at compile time.** Call the instance by name, `ruth_euler_<solver>_nv<width>` (5, 6, 9, 10): the
loops and locals are constant and the whole face inlines, as in FLUME's own kernels. The generic `ruth_euler_<solver>(nv,
...)` selects the same instance at run time for those widths, and the run-time-width body for any other; a run-time
width cost up to 1.35 of the constant one on a core (decision D3).

**Bitwise FLUME, or faster.** `ruth_euler_hllc` is FLUME's HLLC operation for operation: ADAM's regression compares
whole runs bitwise against it. `ruth_euler_hllc_fast` is the same flux in fewer operations, equal to it to roundoff
(4e-15 of the flux and state sizes), 0.63–0.81 of its time on one Xeon 6338 core and 0.72–0.88 on an A30. Use the twin
where a bitwise comparison with FLUME is not needed; keep the verbatim kernel for ADAM's regressions.

**Select inside the face loop, or outside.** `ruth_euler_riemann(id, ...)` dispatches at run time; whether it costs
anything inside a fused face kernel is measured per kernel ([Choosing the solver at run time](./run-time-solver)). The
phase-6 solvers (HLLEM, the two-shock solver, Roe, the low-Mach HLLC variants, the tuned HLLC) are named kernels only:
the dispatcher's register budget is that of its largest branch (decision D4).

**On GPUs, time the device you run on.** The RTX 4070's FP64 rate exaggerates the gain of removing divisions; the A30
and a CPU core decide (plan, §6 Risks).
