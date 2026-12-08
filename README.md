# UniFEM

A MATLAB finite element package for 2D triangular and 3D tetrahedral meshes. Finite elements are defined by a polynomial space and a set of degrees of freedom (DoFs); weak forms are written as symbolic integrands over elements and facets. The package covers continuous Galerkin (CG), Crouzeix–Raviart (CR), discontinuous Galerkin (DG), mixed (MFE), hybridizable DG (HDG) and staggered DG (SDG) methods.

## Requirements

- MATLAB R2025a or later (the examples and demos are plain-text live scripts, introduced in R2025a). Developed and tested with R2025a Update 1.
- Symbolic Math Toolbox.

## Getting started

```matlab
addpath("FEM_Package");
```

Then open any script in `FEM_Example/` in the MATLAB Live Editor and run it section by section. `FEM_Example/Poisson_CG.m` is the simplest one. Its core lines are:

```matlab
u = Fcn("D2", "sin(pi*x)*sin(pi*y)+x*y");                    % exact solution
d0_u = [0; 0]; dx_u = [1; 0]; dy_u = [0; 1]; grad_u = cat(3, dx_u, dy_u); dxx_u = [2; 0]; dyy_u = [0; 2];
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
| Reference entities and symbolic functions | `MshEnt` (reference point / segment / triangle / tetrahedron and their facets), `Fcn` (symbolic scalar, vector and matrix functions), `Tfm` (maps between physical and reference entities) | `test_MshEnt`, `test_Fcn`, `test_Tfm` |
| Quadrature | `GInt`: Gauss rules on triangles (degree 0–8), segments (0–9) and tetrahedra (0–7) | `test_GInt` |
| Mesh | `Msh` with `Node`, `Edge`, `Face`, `Elem`; `Msh.auto` (builds edges, faces and orientations from node coordinates and element connectivity); structured generators `mshD2TS` (rectangle) and `mshD3TS` (cuboid); `mshSplit` (Alfeld split, used by SDG) | `test_Msh` |
| Degrees of freedom | `DoF`, `NdDoF` (point values and derivatives), `MoDoF` (moments on entities) | `test_DoF` |
| Elements and spaces | `FE` (element from a polynomial space and DoFs; `"map"`: `"none"`, `"affine"`, `"piolaDiv"`, `"piolaCurl"`), `FES` (global space, DoF numbering, boundary conditions), `FEF` (finite element function) | `test_FE`, `test_FES`, `test_FEF` |
| Boundary conditions | `BC`: on nodes, edges, faces or individual DoFs | `test_BC` |
| Forms and solvers | `DLF` / `SLF` (bilinear / linear forms), `LDLF` / `LSLF` (their linearizations for nonlinear problems), `Norm`, `assemble`, `eNorm` (error norms), `condSolve` (static condensation) | examples |
| Plotting | `plotFEF`, `plotFcn` (2D), `Msh.figure` (2D and 3D meshes) | examples |

Elements used in the tests and examples include Lagrange P0–P3, discontinuous P1, Crouzeix–Raviart, Raviart–Thomas RT0, Brezzi–Douglas–Marini BDM1, Nédélec NED1, facet trace spaces, and SDG spaces for scalar, vector and matrix unknowns. Other elements are defined in the same way from a polynomial space and DoFs. In 3D and for higher-order elements, use `"map", "affine"` or a Piola map: constructing them with `"none"` is very slow.

## Examples

| Problem | 2D | 3D |
|---|---|---|
| Poisson, CG (P1, P2) | `Poisson_CG` | `Poisson_CG_3D` |
| Poisson, CR | `Poisson_CR` | `Poisson_CR_3D` |
| Poisson, DG | `Poisson_DG` | `Poisson_DG_3D` |
| Poisson, mixed (RT / BDM) | `Posisson_MFE` | `Poisson_MFE_3D` |
| Poisson, HDG | `Posisson_HDG` | `Poisson_HDG_3D` |
| Poisson, SDG | `Poisson_SDG` | `Poisson_SDG_3D` |
| Nonlinear Poisson, CG | `Nonlinear_Poisson` | |
| Stokes, SDG | `Stokes_SDG` | `Stokes_SDG_3D` |
| Brinkman, hybridized SDG | `Brinkman_SDG` | `Brinkman_SDG_3D` |

## Tests

```matlab
runTests                                         % fast tests (unit tests and small-mesh regression)
runTests("Fast", "class", ["FETest", "FESTest"]) % selected test classes only
runTests("Slow")                                 % convergence tests and full examples
runTests("All")
```

Tags: `Fast` (default), `Slow`, `Regression`, `Style`, `All`. The fast tests take about 8 minutes; the slow ones considerably longer.

## Limitations

- Solutions can be plotted in 2D only; there is no VTK export.
- Mesh generators cover rectangles and cuboids only (structured); other meshes are built with `Msh.auto` from node coordinates and element connectivity, and there is no reader for mesh file formats.
- In 3D, forms are integrated over elements and faces, not over edges.
- `FEF` evaluates a function at given points inside given elements; it does not locate points in the mesh.

## License

MIT; see `LICENSE`.
