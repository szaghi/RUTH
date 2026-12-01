# Choosing the solver at run time

A solver chosen in an input file must reach the face loop somehow. RUTH offers two ways (decision D4), and the choice
between them is a measurement, not a taste.

## Inside the loop: the dispatcher

```fortran
use ruth, only : R_P, RUTH_EULER_SOLVER_HLLC, ruth_euler_riemann

!$acc parallel loop present(qL, qR, f)
do i = 1, nfaces
   call ruth_euler_riemann(id=solver_id, nv=nv, gamma=gamma, d=1, qL=qL(:,i), qR=qR(:,i), f=f(:,i))
enddo
```

`ruth_euler_riemann` is `pure` and device-callable: one `select case` on the id around the named entry points. It gives
each solver's flux **bit for bit** (`ruth_test_dispatch`, 3 of 3 solvers), and a NaN flux for an id it does not know,
since device code cannot stop. There is one dispatcher per system, never one across systems: an Euler run never carries
the registers of an MHD solver.

## Outside the loop: static binding

```fortran
select case(solver_id)
case(RUTH_EULER_SOLVER_LLF)
   !$acc parallel loop present(qL, qR, f)
   do i = 1, nfaces
      call ruth_euler_llf(nv, gamma, 1, qL(:,i), qR(:,i), f(:,i))
   enddo
case(RUTH_EULER_SOLVER_HLLC)
   ! ... the same loop with ruth_euler_hllc
endselect
```

One loop per solver, each with its solver inlined: the compiler sees a single kernel per loop.

## Which one

The `select case` costs a branch per face and, on a GPU, the register budget of the largest solver it can reach. The
probe of plan #1 (§2) measured the dispatcher at 0.95–1.07 of static binding on an RTX 4070 and nothing measurable on a
core, with the kernels isolated. Step 3.6 measures it again with RUTH's kernels on the RTX 4070, an A30 and a CPU core,
and step 4.2 inside FLUME's fused face kernel, where register pressure is real. The rule until then:

- a loop that does little besides the flux (a benchmark, a first-order scheme): either; the dispatcher is simpler;
- a fused kernel that holds a reconstruction, a characteristic projection and the flux at once: hoist the choice out
  (static binding), unless the measurement of step 4.2 says the dispatcher is free there.

## The width

The same choice exists for the width. `ruth_euler_hllc(nv, ...)` selects, by `nv`, the instance of that width
(`ruth_euler_hllc_nv5`, `_nv6`, `_nv9`, `_nv10`: FLUME's widths, each with constant loops and locals) or, for any other
width, the body with `nv` a dummy. A caller whose width is a compile-time constant, as FLUME's is, may call the
instance by name; the selection costs nothing measurable when `nv` is a constant at the call site (step 3.8: the entry
point over the instance at most 1.000 on an A30). The dispatcher selects the width first, then the solver: with the
solver chosen first and the width inside, it cost 4.8 % over static binding at nv = 5 on an A30.
