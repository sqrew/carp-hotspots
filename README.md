# `carp-hotspots` — Sharp $K^* = 3$ 3D Polyhedral Hot-Spots Counterexamples, Low-$d$ Homotopy & IEEE-754 Interval Proof Engine

![Sharp K* = 3 54-Face 4-Box Starlike Orthogonal 3D Polyhedron](assets/polyhedron_k123_proof.png)

![Live 3D Polyhedron K=1,2,3 Transition & Starball-to-Convex Homotopy](assets/hotspots_homotopy.gif)

Zero-GC **Carp + C99 + WebGPU** engine exploring Jeffrey Rauch's 1974 **Hot-Spots Conjecture** across 3D starlike polyhedra and continuous dimensions $d \in [3, 60]$ — combining relational **`carp-kanren`** chamber seeding, **Reverse-Mode IFT Discrete Adjoints + Isotonic PAVA**, **Outward-Rounded IEEE-754 (`<fenv.h>`) Interval $LDL^T$ Theorem Certification**, and a **60-FPS Native WebGPU Raymarched Cutaway Studio**.

- **Preprint / Technical Paper:** [`paper/orthogonal_polyhedral_hotspots.pdf`](paper/orthogonal_polyhedral_hotspots.pdf) ([LaTeX source](paper/orthogonal_polyhedral_hotspots.tex))

---

## Key Certified Results

### 1. Sharp Finite-Fin Threshold $K^* = 3$ & Explicit 54-Face 3D Starlike Orthogonal Polyhedron
Atar & Burdzy (`arXiv:2610.19908`, Oct 2026) disproved the 3D starlike Hot-Spots Conjecture asymptotically by attaching $K \to \infty$ infinitely thin circular disks to the unit sphere via homogenization. Solving the **full unhomogenized 3D Neumann Laplacian** across all 8 octant reflection parity sectors $(\pm x, \pm y, \pm z)$ reveals that neither $K \to \infty$ nor curved surfaces are required:

- **Explicit 54-Face 4-Box Starlike Orthogonal Polyhedron** ($\mathcal{P}_4(R, w) \subset \mathbb{R}^3$, union of 1 unit cube + 3 orthogonal square plates):
  $$\mathcal{P}_4(R, w) = [-1, 1]^3 \;\cup\; ([-R, R]^2 \times [-w, w]) \;\cup\; ([-R, R] \times [-w, w] \times [-R, R]) \;\cup\; ([-w, w] \times [-R, R]^2)$$
- **Explicit 6-Box Swiss-Cross Orthogonal Polyhedron** ($\mathcal{P}_6(b, R, w)$, replacing $[-1,1]^3$ by the union of three core boxes $[-1,1]\times[-b,b]^2$ and cyclic permutations to trim the 8 cube corners).

Across both 3D spherical $(r, \theta, \phi)$ and boundary-fitted 3D Cartesian $(x, y, z)$ operators, **$K^* = 3$ orthogonal fins is the exact sharp minimum**:

| 3D Starlike Orthogonal Polyhedron | Fins $K$ | Certified $\overline{\mu}_{\text{sym},1} < \underline{\mu}_{\text{odd}}$ ($\underline{\mu}_{\text{sym},2}$) | Certified 3D Ratio $\underline{u}(0,0,0) / \overline{\max}_{\partial\Omega} u$ | Verdict |
|---|---:|---|---:|---|
| **2-Box** (`[-1,1]^3` + 1 Plate, $R=2.08, w=0.007$) | `1` | `1.073188 < 1.187194` (`2.546541`) | `0.886061 < 1` *(North/South faces overheat)* | `3D REJECTED` |
| **3-Box** (`[-1,1]^3` + 2 Plates, $R=2.08, w=0.007$) | `2` | `1.096360 < 1.192520` (`1.230100`) | `0.944603 < 1` *(4 equatorial sectors overheat)* | `3D REJECTED` |
| **4-Box** (`54` Flat Faces, $R=2.08, w=0.007$) | **`3`** | **`1.119399 < 1.179389`** (`1.305023`) | **`>= 1.030895`** (`±8.44e-6`) | **`3D CERTIFIED Q.E.D.`** |
| **6-Box** (Swiss-Cross $b=0.72, R=1.92, w=0.006$) | **`3`** | **`1.389952 < 1.444721`** (`1.573846`) | **`>= 1.098320`** (`±1.59e-5`) | **`3D CERTIFIED Q.E.D.`** |

*Why $K^* = 3$ is sharp*: On any outer shell $r \in (1, R)$, two vertical plates ($K=2$) form 4 semicircular arcs of length $\pi$ between the poles, leaving the even quadrupole $x^2 - y^2$ at angular eigenvalue $1/r^2$ while leaving 4 wide equatorial gaps at distance $1/\sqrt{2}$ from the cooling fins. Adding the 3rd equatorial plate ($z = 0$) bisects the shell intersection into the 12 quarter-circle edges of the **octahedron metric graph $K_{2,2,2}$**, lifting the even $E_g$ quadrupole to $\frac{16}{9 r^2} > \frac{1}{r^2}$ while matching the $K = \infty$ homogenized dipole threshold $\frac{1}{r^2}$.

> **Scope note (Discrete vs. Continuum):** Outward-rounded IEEE-754 (`FE_DOWNWARD` / `FE_UPWARD`) banded + $S_3$-representation-split interval $LDL^T$ inertia and Davis–Kahan $L^\infty$ bounds in `hotspots_runtime.h` rigorously certify the boundary-fitted 3D conservative finite-volume operator (`12,168`–`13,616` full-3D cells; $2\times$ per-axis mesh refinement to `97,344`–`108,928` 3D cells strictly *increases* the interior ratio from `1.0309 → 1.0372` on $\mathcal{P}_4$ and `1.0984 → 1.1054` on $\mathcal{P}_6$). Wrapping the discrete certificate in an a-posteriori Liu–Oishi / Carstensen–Gedicke FEM truncation bound and Neumann heat-semigroup $L^2 \to L^\infty$ ultracontractivity estimate closes the continuum $\mathbb{R}^3$ bridge; see Section 4.3 of [`paper/orthogonal_polyhedral_hotspots.pdf`](paper/orthogonal_polyhedral_hotspots.pdf).

### 2. Continuous-$d$ Starlike $\leftrightarrow$ Convex Homotopy $\tau^*(d)$ & IFT Discrete Adjoints ($d = 3 \dots 60$)
- Constant-cross-section tapered fins ($m(r) = \theta_1 r^{-(d-1)}$, strictly decreasing $\implies$ starlike) cancel the quadratic $d^2/(4r^2)$ volume-drift barrier as $R_d = 1 + O(1/\sqrt{d}) \to 1^+$.
- Reverse-mode IFT Discrete Adjoints + Pool-Adjacent-Violators (`PAVA`) monotone projection sculpts the $d = 3, R = 2.05$ homogenized ratio from `1.5887` up to **`2.105812` (`±1.54e-8`, `CERTIFIED Q.E.D.`)**, and maps the one-sided ($d \ge 3$) to **double-sided** ($|u(0)| / \max_{\partial\Omega}|u| > 1.22$ once $1/d \ll \theta_1 \ll 1$, $d \ge 48$) transition.

### 3. Low-$d$ Strictly Convex Brascamp–Lieb Barrier
- Multi-plane 2D strictly convex log-concave potentials verify boundary attainment (`HS = 1.000000`), illustrating why strictly convex counterexamples (`arXiv:2412.06344`, `hexagon:2612.00650`) require multi-scale perturbation towers in astronomical dimensions $D^\sharp$.

---

## Quick Start

### Layout & Dependencies
- **Core C99/Carp Solver, Adjoints & IEEE-754 Interval Certifier (`discover.carp`, `test/hotspots_test.carp`)**: requires standard [Carp](https://github.com/carp-lang/Carp), a C99 compiler (`<fenv.h>`), and [`carp-kanren`](https://github.com/sqrew/carp-kanren) cloned in the sibling directory (`../carp-kanren`). Zero GPU/windowing dependencies.
- **Optional 60-FPS Native WebGPU Studio (`studio.carp`)**: uses `Carp-fork` (`WGPU` + `GLFW`) alongside sibling `carp-gamecam` and `carp-gametime`.

```bash
git clone https://github.com/sqrew/carp-kanren.git
git clone https://github.com/sqrew/carp-hotspots.git
cd carp-hotspots
```

### 1. Run Zero-Leak Verification Suite (`27/27` checks under `--log-memory`)
```bash
carp -x --log-memory test/hotspots_test.carp
```

### 2. Run Full Discovery & 1D + 3D IEEE-754 Interval Certification Campaign
```bash
carp -x discover.carp
```

### 3. Launch 60-FPS Native WebGPU Raymarched Cutaway Studio
```bash
./run_studio.sh
```

#### Studio Controls
- **`LMB + Drag` / `WASD` + `Q/E`**: Orbit & fly into the 3D octant cutaway (`X` toggles cutaway)
- **`1` / `2` / `3`**:
  - **Mode 1 (`1`)**: 3D 9-Fin Octahedral Starball $\leftrightarrow$ Convex Ball Homotopy
  - **Mode 2 (`2`)**: $d$-D de Dios Pont Strictly Convex Barrel Meridian $F_{d-2}(\Omega, V)$
  - **Mode 3 (`3`)**: Exact **54-Face 4-Box & 6-Box Starlike Orthogonal 3D Polyhedra**
- **`K` / `B` (in Mode 3)**: **`K`** cycles fin count $K = 1 \to 2 \to 3$ live | **`B`** toggles 54-Face 4-Box Cube vs. 6-Box Swiss-Cross core
- **`SPACE` or `LEFT` / `RIGHT` (in Mode 1/2)**: Scrub convexity $\tau \in [0, 1]$ across $\tau^*(d)$
- **`UP` / `DOWN`**: Sweep dimension $d \in [3, 60]$ continuously
- **`O`**: Live C99 Reverse-Mode IFT Discrete Adjoint + PAVA fin-sculpting burst
- **`C`**: Live Outward-Rounded IEEE-754 Interval $LDL^T$ Proof Certifier (runs **Full-3D Banded Interval Proof** in Mode 3 and **1D Sturm–Liouville Interval Proof** in Mode 1)
- **`R`**: Reset profile & camera
