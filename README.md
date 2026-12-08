# UniFEM

**A unified finite element software framework for method developers.** UniFEM implements a new finite element method directly from its mathematical formulation: the element and the scheme are specified by features read off the formulation, and UniFEM translates them, layer by layer, into the algebraic system.

## Why UniFEM

A finite element method can be viewed along an axis. At one end is the design: the discrete formulation, written in mathematical language as finite elements (the element shape, the local function space, the degrees of freedom and how they are shared between elements) and a variational form. At the other end is what the computer solves: an algebraic system $Ax = b$. Between them lie several layers of translation: the nodal basis, the mapping from the reference element to the physical elements, the local-to-global map that enforces continuity, quadrature and element matrices, assembly and boundary conditions.

```mermaid
flowchart LR
    subgraph design["Design: the discrete formulation"]
        E["Finite element:<br/>element shape, local space,<br/>degrees of freedom and how<br/>they are shared between elements"]
        W["Scheme:<br/>terms of the variational form"]
    end
    subgraph unifem["Translated by UniFEM"]
        B["Nodal basis"] --> M["Reference-to-physical<br/>mapping"] --> G["Local-to-global map<br/>(continuity)"] --> Q["Quadrature and<br/>element matrices"] --> A["Assembly and<br/>boundary conditions"]
    end
    S["Computer: Ax = b"]
    E --> B
    W --> Q
    A --> S
```

Most finite element software follows one of two approaches. Either the elements and discretizations are built in, and a method outside that set cannot be expressed; or the software provides extension points, and the user translates the mathematics into code by hand: basis functions, element matrices, or local-to-global maps.

UniFEM keeps the user at the design end. A new element is given by its defining data and a new scheme by the terms of its variational form; every layer in between is generated. Conforming, nonconforming, discontinuous, mixed, hybridizable and staggered DG methods are all different inputs to the same framework, with no basis functions or local-to-global maps written by hand. This makes UniFEM well suited to prototyping new elements and schemes, verifying their convergence, comparing variants, and teaching how finite element methods are built.

## Two inputs, read off the formulation

**Finite elements.** A finite element is specified by Ciarlet's triple $(K, P, \Sigma)$, i.e. a reference element $K$, a local function space $P$ and a set of degrees of freedom $\Sigma$ (point values, derivatives, or moments over vertices, edges, faces or the element), together with the association of each degree of freedom with entities of $K$: which entities, whether it is shared with neighboring elements, and whether it depends on the orientation of the entity. UniFEM computes the nodal basis from $(P, \Sigma)$ and derives the local-to-global map from the association. The continuity of the global space is therefore part of the element description:

| Degrees of freedom | Global space |
|---|---|
| point values at vertices, shared | continuous ($H^1$-conforming) |
| normal moments over facets, shared and oriented | $H(\mathrm{div})$-conforming |
| tangential moments over edges, shared and oriented | $H(\mathrm{curl})$-conforming |
| not shared | discontinuous |
| on selected local edges or faces only | partially continuous, e.g. staggered DG (SDG) |

**Schemes.** Each term of a variational form is an integral, over elements or over facets, of a coefficient times a differential operator applied to the trial function times one applied to the test function. Its features (the integration domain, the coefficient, the two operators, the trace on a facet (from either side, a jump or an average), and the quadrature) are the arguments of one `DLF` (bilinear form) or `SLF` (linear form). A scheme is the list of its terms; multi-field problems are assembled into block systems from the same list.

## From the paper to code

Each example below starts from the formulation as it appears in a paper, lists the features to read off, and gives the resulting input.

One convention is used in all three examples: mesh entities are identified by their dimension, 0 for vertices, 1 for edges, 2 for faces and 3 for volumes; in 2D the element itself is the entity of dimension 2. This dimension (`EntDim`) attaches degrees of freedom to entities of the reference element, with `EntIdx` selecting particular local entities.

### Example 1: Raviart–Thomas element $RT_0$ on a tetrahedron

**In the paper.**

```math
K \text{ a tetrahedron}, \qquad P = P_0(K)^3 + \boldsymbol{x}\, P_0(K), \qquad
\Sigma = \Big\{\, v \mapsto \int_F v \cdot n_F \, ds \;:\; F \text{ a face of } K \Big\}
```

The global space is $H(\mathrm{div})$-conforming: $v \cdot n_F$ is single-valued across interior faces, with $n_F$ a globally fixed normal.

**Features.**

| Feature | In the formulation | Input |
|---|---|---|
| Reference element | tetrahedron | `"D3T"` |
| Local function space | $P_0^3 + \boldsymbol{x} P_0$, spanned by $(1,0,0), (0,1,0), (0,0,1), (x,y,z)$ | columns of `"[1,0,0; 0,1,0; 0,0,1; x,y,z].'"` |
| Degrees of freedom | moments $\int_F v \cdot n_F \, q \, ds$ with $q = 1$ | `MoDoF` with weight `Fcn.cst(1)`, operator `d0_u` (value of $v$) and `"coef", UNV` (normal component) |
| Entities | the faces | `EntDim` = 2 |
| Continuity | normal moments shared across faces | shared (default on facets), `"orien", true` |
| Mapping | contravariant Piola, which preserves normal moments | `"map", "piolaDiv"` |
| Quadrature of the moments | exact for degree 1 on a face | `GInt("D3F", 1)` |

**Input.**

```matlab
RT0_FE = FE("D3T", "[1,0,0; 0,1,0; 0,0,1; x,y,z].'", ...
    MoDoF("D3", MshEnt("D3T").msh, 2, Fcn.cst(1), d0_u, "coef", UNV, "orien", true, "GInt", GInt("D3F", 1)), ...
    "map", "piolaDiv");
```

### Example 2: staggered continuity with the $SDG_1$ elements

**In the paper.** The mesh $\mathcal{T}_h$ is the Alfeld split of a triangulation: each triangle is divided into three at its barycenter. Each sub-triangle $K$ has one primal edge $e_1$, lying on an edge of the original triangulation, and two dual edges $e_2, e_3$ through the barycenter. Let $\mathcal{F}^{pr,o}_h$ be the interior primal edges and $\mathcal{F}^{dl}_h$ the dual edges.

```math
P_h = \{\, q \in L^2(\Omega) : q|_K \in P_1(K)\ \forall K \in \mathcal{T}_h,\ [q]_e = 0\ \forall e \in \mathcal{F}^{pr,o}_h \,\}, \qquad
U_h = \{\, v \in L^2(\Omega)^2 : v|_K \in P_1(K)^2\ \forall K \in \mathcal{T}_h,\ [v \cdot n]_e = 0\ \forall e \in \mathcal{F}^{dl}_h \,\}
```

with degrees of freedom on each $K$ ($s \in [0, 1]$ the parameter along the edge):

```math
q:\ \int_{e_1} q \, ds,\ \int_{e_1} q \, (s - \tfrac12) \, ds,\ \int_K q \, dx; \qquad
v:\ \int_{e_i} v \cdot n \, ds,\ \int_{e_i} v \cdot n \, (s - \tfrac12) \, ds \ \text{ on both dual edges },\ \int_K v \, dx.
```

**Features.** In a sub-triangle created by `mshSplit`, local edge 1 is the primal edge and local edges 2 and 3 are the dual edges.

| Feature | Scalar $q \in P_h$ | Vector $v \in U_h$ |
|---|---|---|
| Local function space | $P_1$: `"[1,x,y]"` | $P_1^2$: `FE.repFS("[1,x,y]", [2, 1])` |
| Edge moments | $q$, weights $1$ and $s - \frac12$, on the primal edge: `EntIdx` = 1 | $v \cdot n$ (`"coef", UNV`), weights $1$ and $s - \frac12$, on the dual edges: `EntIdx` = `[2, 3]` |
| Element moments | weight $1$: `EntDim` = 2, `Fcn.cst(1)` | weights $(1, 0)$ and $(0, 1)$ |
| Continuity | across primal edges: edge moments shared (default) | normal component across dual edges: shared, `"orien", true` |

No degree of freedom of $q$ lies on a dual edge, and none of $v$ on a primal edge, so each space is discontinuous where the other is continuous.

**Input.**

```matlab
msh = mshSplit(mshD2TS([0, 1, 0, 1], 16));
SDG_1S_FE = FE("D2T", "[1,x,y]", ...
    [MoDoF("D2", MshEnt("D2T").msh, 1, Fcn.cst(1), d0_p, "EntIdx", 1, "GInt", GInt("D2L", 4)), ...
     MoDoF("D2", MshEnt("D2T").msh, 1, Fcn("D2R1", "s-1/2"), d0_p, "EntIdx", 1, "GInt", GInt("D2L", 4)), ...
     MoDoF("D2", MshEnt("D2T").msh, 2, Fcn.cst(1), d0_p, "GInt", GInt("D2T", 2))]);
SDG_1V_FE = FE("D2T", FE.repFS("[1,x,y]", [2, 1]), ...
    [MoDoF("D2", MshEnt("D2T").msh, 1, Fcn.cst(1), d0_u, "coef", UNV, "EntIdx", [2, 3], "orien", true, "GInt", GInt("D2L", 4)), ...
     MoDoF("D2", MshEnt("D2T").msh, 1, Fcn("D2R1", "s-1/2"), d0_u, "coef", UNV, "EntIdx", [2, 3], "orien", true, "GInt", GInt("D2L", 4)), ...
     MoDoF("D2", MshEnt("D2T").msh, 2, [Fcn.cst([1; 0]), Fcn.cst([0; 1])], d0_u, "GInt", GInt("D2T", 2))]);
```

### Example 3: a hybridizable DG (HDG) scheme for the Poisson equation

**In the paper.** With the discontinuous spaces

```math
U_h = \{\, v \in L^2(\Omega)^2 : v|_K \in P_1(K)^2 \,\}, \qquad
P_h = \{\, q \in L^2(\Omega) : q|_K \in P_1(K) \,\}, \qquad
\Lambda_h = \{\, \mu \in L^2(\mathcal{E}_h) : \mu|_e \in P_1(e) \,\},
```

find $(u_h, p_h, \lambda_h) \in U_h \times P_h \times \Lambda_h$ such that, for all $v_h \in U_h$,

```math
\int_\Omega u_h \cdot v_h \, dx \;+\; \sum_{K} \int_K p_h \, \nabla \cdot v_h \, dx \;-\; \sum_{e \in \mathcal{E}_h} \int_e \lambda_h \, [v_h] \cdot n_e \, ds \;=\; 0,
```

together with two more equations tested with $q_h \in P_h$ and $\mu_h \in \Lambda_h$.

**Features.** Each term gives one form. The quadrature degree is the polynomial degree of the integrand.

| Term | Domain (`EntDim`) | Coefficient | Trial function, operator | Test function, operator | Quadrature |
|---|---|---|---|---|---|
| $\int_\Omega u_h \cdot v_h$ | elements (2) | $1$ | $u_h$, value `d0_u` | $v_h$, value `d0_v` | degree 2 |
| $\sum_K \int_K p_h \, \nabla \cdot v_h$ | elements (2) | $1$ | $p_h$, value `d0_p` | $v_h$, divergence `div_v` | degree 1 |
| $-\sum_e \int_e \lambda_h \, [v_h] \cdot n_e$ | edges (1) | $-n_e$: `-UNV` | $\lambda_h$, value `d0_l` | $v_h$, value `d0_v`, jump (`"tstOpr", "jump"`) | degree 2 |

**Input.** The fields are numbered by their position in the lists of trial and test spaces.

```matlab
trls = [Uh, Ph, Lh]; tsts = [Uh, Ph, Lh];
iu = 1; ip = 2; il = 3; iv = 1;
Auv = DLF(msh, 2, Fcn.cst(1), d0_u, d0_v, "iTrl", iu, "iTst", iv, "GInt", GInt("D2T", 2));
Bpv = DLF(msh, 2, Fcn.cst(1), d0_p, div_v, "iTrl", ip, "iTst", iv, "GInt", GInt("D2T", 1));
Blv = DLF.interface(msh, 1, -UNV, d0_l, d0_v, "iTrl", il, "iTst", iv, "tstOpr", "jump", "GInt", GInt("D2L", 2));
```

The other two equations are entered in the same way, and `[Stiff, Load] = assemble(msh, trls, tsts, Auvs, Fvs)` builds the block system from the lists of bilinear and linear forms. The full scheme, including the numerical flux and boundary conditions, is in [`Posisson_HDG`](FEM_Example/Posisson_HDG.m).

## What UniFEM does for you

- Computes the nodal basis, dual to the degrees of freedom, symbolically.
- Maps it from the reference element to the physical elements: affine, or contravariant / covariant Piola for $H(\mathrm{div})$ / $H(\mathrm{curl})$ elements.
- Builds the local-to-global map, including orientation and continuity, from the entity association of the degrees of freedom.
- Evaluates each term by Gaussian quadrature over elements and facets (one-sided traces, jumps, averages) and assembles single-field or block systems.
- Imposes essential boundary conditions on nodes, edges, faces or individual degrees of freedom.
- Provides static condensation, error norms with respect to exact solutions, plotting of meshes and finite element functions, and forms that depend on a previous iterate (`LDLF`, `LSLF`) for nonlinear problems.

## Requirements

- MATLAB R2025a or later (the examples and tutorials are plain-text live scripts, introduced in R2025a). Developed and tested with R2025a Update 1.
- Symbolic Math Toolbox.

## Getting started

```matlab
addpath("FEM_Package");
```

Then open any script in `FEM_Example/` in the MATLAB Live Editor and run it section by section. `FEM_Example/Poisson_CG.m` is the simplest one; its core lines are a complete pipeline from the exact solution to the plot:

```matlab
u = Fcn("D2", "sin(pi*x)*sin(pi*y)+x*y");                    % exact solution
d0_u = [0; 0]; dx_u = [1; 0]; dy_u = [0; 1];                 % derivative orders
grad_u = cat(3, dx_u, dy_u); dxx_u = [2; 0]; dyy_u = [0; 2];
f = - dif(u, dxx_u) - dif(u, dyy_u);                         % right-hand side
msh = mshD2TS([0, 1, 0, 1], 16);                             % structured mesh of the unit square
DirNode = find(ismember(msh.node.type, [1, 2, -1, -2, -3])); % Dirichlet nodes

P1_FE = FE("D2T", "[1,x,y]", NdDoF("D2", MshEnt("D2T").msh, 0, [], d0_u));
P1_FES = FES(msh, P1_FE, BC(u, "node", DirNode));

Auv = DLF(msh, 2, Fcn.cst(1), grad_u, grad_u, "GInt", GInt("D2T", 0));
Fv = SLF(msh, 2, f, d0_u, "GInt", GInt("D2T", 2));
[Stiff, Load] = assemble(msh, P1_FES, P1_FES, Auv, Fv);
uh = FEF(P1_FES, Stiff \ Load);
plotFEF(uh);
```

The full script also imposes a Neumann condition and computes L2 and H1 errors.

## Current scope

The framework places no restriction on the element or the scheme: any element given by a reference element, a local function space and degrees of freedom with their entity association, and any variational form built from integral terms, is a valid input. At present:

- **Geometry.** Triangles and tetrahedra, with their edges and faces, are implemented. Entity types are dispatched through a type table, which leaves room for other shapes as new types.
- **Meshes.** Any triangular or tetrahedral mesh can be used: `Msh.auto` builds the full topology from node coordinates and element connectivity. Structured generators for rectangles and cuboids (`mshD2TS`, `mshD3TS`) and Alfeld splitting (`mshSplit`) are included for convenience.
- **Performance.** Elements are constructed symbolically in MATLAB, which suits method development on moderate meshes.

## Repository layout

| Folder / file | Content |
|---|---|
| `FEM_Package/` | The package. Add it to the MATLAB path. |
| `FEM_Example/` | Worked examples (live scripts), one method per file. |
| `FEM_Test/demo/` | Tutorials (live scripts), one class per file. The `test_` prefix is historical: these are walkthroughs, not tests. |
| `FEM_Test/unit/` | Unit and convergence tests (`matlab.unittest`). |
| `FEM_Test/baseline/` | 2D regression baseline and the scripts that compute it. |
| `runTests.m` | Test runner. |

## Package overview

| Layer | Files | Tutorial |
|---|---|---|
| Reference entities and symbolic functions | `MshEnt` (reference point / segment / triangle / tetrahedron and their facets), `Fcn` (symbolic scalar, vector and matrix functions), `Tfm` (maps between physical and reference entities) | [`test_MshEnt`](FEM_Test/demo/test_MshEnt.m), [`test_Fcn`](FEM_Test/demo/test_Fcn.m), [`test_Tfm`](FEM_Test/demo/test_Tfm.m) |
| Quadrature | `GInt`: Gaussian quadrature rules on triangles (degree 0–8), segments (0–9) and tetrahedra (0–7) | [`test_GInt`](FEM_Test/demo/test_GInt.m) |
| Mesh | `Msh` with `Node`, `Edge`, `Face`, `Elem`; `Msh.auto` (builds edges, faces and orientations from node coordinates and element connectivity); structured generators `mshD2TS` (rectangle) and `mshD3TS` (cuboid); `mshSplit` (Alfeld split) | [`test_Msh`](FEM_Test/demo/test_Msh.m) |
| Degrees of freedom | `DoF`, `NdDoF` (point values and derivatives), `MoDoF` (moments over entities) | [`test_DoF`](FEM_Test/demo/test_DoF.m) |
| Elements and spaces | `FE` (element from a polynomial space and DoFs; `"map"`: `"none"`, `"affine"`, `"piolaDiv"`, `"piolaCurl"`), `FES` (global space, DoF numbering, boundary conditions), `FEF` (finite element function) | [`test_FE`](FEM_Test/demo/test_FE.m), [`test_FES`](FEM_Test/demo/test_FES.m), [`test_FEF`](FEM_Test/demo/test_FEF.m) |
| Boundary conditions | `BC`: essential boundary conditions on nodes, edges, faces or individual DoFs | [`test_BC`](FEM_Test/demo/test_BC.m) |
| Forms and solvers | `DLF` / `SLF` (bilinear / linear forms), `LDLF` / `LSLF` (forms depending on a previous iterate, for nonlinear problems), `Norm`, `assemble`, `eNorm` (error norms), `condSolve` (static condensation) | examples |
| Plotting | `plotFEF`, `plotFcn` (2D), `Msh.figure` (2D and 3D meshes) | examples |

For 3D and higher-order elements, use `"map", "affine"` or a Piola map: with `"none"` the DoF matrix is inverted symbolically on a general element with symbolic vertices, which is slow in 3D (about 20 minutes for P2).

## Examples

The examples illustrate the framework on standard problems; they are not a list of supported methods. Elements used in them include Lagrange P0–P3, discontinuous P1, Crouzeix–Raviart, Raviart–Thomas RT0, Brezzi–Douglas–Marini BDM1, Nédélec NED1, facet trace spaces, and SDG spaces for scalar, vector and matrix unknowns.

| Problem | 2D | 3D |
|---|---|---|
| Poisson, CG (P1, P2) | [`Poisson_CG`](FEM_Example/Poisson_CG.m) | [`Poisson_CG_3D`](FEM_Example/Poisson_CG_3D.m) |
| Poisson, CR | [`Poisson_CR`](FEM_Example/Poisson_CR.m) | [`Poisson_CR_3D`](FEM_Example/Poisson_CR_3D.m) |
| Poisson, DG | [`Poisson_DG`](FEM_Example/Poisson_DG.m) | [`Poisson_DG_3D`](FEM_Example/Poisson_DG_3D.m) |
| Poisson, mixed (RT / BDM) | [`Posisson_MFE`](FEM_Example/Posisson_MFE.m) | [`Poisson_MFE_3D`](FEM_Example/Poisson_MFE_3D.m) |
| Poisson, HDG | [`Posisson_HDG`](FEM_Example/Posisson_HDG.m) | [`Poisson_HDG_3D`](FEM_Example/Poisson_HDG_3D.m) |
| Poisson, SDG | [`Poisson_SDG`](FEM_Example/Poisson_SDG.m) | [`Poisson_SDG_3D`](FEM_Example/Poisson_SDG_3D.m) |
| Nonlinear Poisson, CG | [`Nonlinear_Poisson`](FEM_Example/Nonlinear_Poisson.m) | |
| Stokes, SDG | [`Stokes_SDG`](FEM_Example/Stokes_SDG.m) | [`Stokes_SDG_3D`](FEM_Example/Stokes_SDG_3D.m) |
| Brinkman, hybridized SDG | [`Brinkman_SDG`](FEM_Example/Brinkman_SDG.m) | [`Brinkman_SDG_3D`](FEM_Example/Brinkman_SDG_3D.m) |

## Tests

```matlab
runTests                                         % fast tests (unit tests and small-mesh regression)
runTests("Fast", "class", ["FETest", "FESTest"]) % selected test classes only
runTests("Slow")                                 % convergence tests and full examples
runTests("All")
```

Tags: `Fast` (default), `Slow`, `Regression`, `Style`, `All`. The fast tests take about 8 minutes; the slow ones considerably longer.

## License

MIT; see `LICENSE`.
