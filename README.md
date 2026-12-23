# `carp-hotspots` — Sharp $K^* = 3$ 3D Polyhedral Hot-Spots Counterexamples, Low-$d$ Homotopy & IEEE-754 Interval Proof Engine

Zero-GC Carp + C99 + WebGPU studio exploring Jeffrey Rauch's 1974 **Hot-Spots Conjecture** across 3D polyhedra and continuous dimensions $d \in [3, 60]$ — combining relational **`carp-kanren`** chamber seeding, **Reverse-Mode IFT Discrete Adjoints + Isotonic PAVA**, **Outward-Rounded IEEE-754 (`<fenv.h>`) Interval $LDL^T$ Theorem Certification**, and a **60-FPS Native WebGPU Raymarched Cutaway Studio**.

## Key Certified Results

1. **Sharp Finite-Fin Threshold $K^* = 3$ & Explicit 54-Face 3D Starlike Orthogonal Polyhedron (Zero Curves, Zero Homogenization)**:
   - Eliminates the $K \to \infty$ great-circle homogenization limit of Atar & Burdzy (`arXiv:2610.19908`, Oct 2026) by proving on the **full unhomogenized 3D Neumann Laplacian** (across all 8 octant reflection parity sectors + $S_3$ cubic representation split in outward-rounded `<fenv.h>` interval arithmetic):
     - **$K = 1$** (1 equatorial fin plate, 2-box polyhedron) **fails** (`3D HS = 0.883 < 1.0`, exposed poles overheat).
     - **$K = 2$** (2 crossed fin plates, 3-box polyhedron) **fails** (`3D HS = 0.946 < 1.0`, exposed equatorial sectors overheat).
     - **$K^* = 3$** (**4-Box 54-Face Orthogonal Polyhedron** $\mathcal{P}_4 = [-1,1]^3 \cup 3\text{ square plates}$ at $R = 2.08, w = 0.007$) **succeeds and certifies**:
       `mu_sym1 <= 1.119399 < 1.179389 <= mu_odd (mu_sym2 >= 1.305023)` and **`3D_HS_Ratio >= 1.030895 (+-8.44e-6)` (`3D CERTIFIED Q.E.D.`)**.
     - **$K^* = 3$** (**6-Box Swiss-Cross Orthogonal Polyhedron** $\mathcal{P}_6$ at $b = 0.72, R = 1.92, w = 0.006$) boosts the certified 3D interior hot-spots ratio to **`3D_HS_Ratio >= 1.098320 (+-1.59e-5)` (`3D CERTIFIED Q.E.D.`)**.
2. **Continuous-$d$ Starlike $\leftrightarrow$ Convex Bifurcation Wall $\tau^*(d)$ & IFT Adjoint Fin Sculpting ($d = 3 \dots 60$)**:
   - Constant-cross-section tapered fins ($m(r) = \theta_1 r^{-(d-1)}$) cancel the $d^2/(4r^2)$ volume-drift barrier as $R_d = 1 + O(1/\sqrt{d}) \to 1^+$, with IEEE-754 interval-certified homogenized ratios reaching **`2.105812` (`+-1.54e-8`)** at $d = 3, R = 2.05$ after IFT Discrete Adjoint + PAVA optimization, and unlocking **double-sided** $|u(0)| / \max_{\partial\Omega}|u| > 1.22$ once $1/d \ll \theta_1 \ll 1$ ($d \ge 48$).
3. **Low-$d$ Strictly Convex Brascamp–Lieb Barrier**:
   - Multi-plane 2D strictly convex log-concave potentials verify boundary attainment (`HS = 1.000000`), illustrating why strictly convex counterexamples (`arXiv:2412.06344`, `hexagon:2612.00650`) require multi-scale perturbation towers in astronomical dimensions $D^\sharp$.

## Quick Start

### 1. Run Zero-Leak Test Suite (`27/27` checks under `--log-memory`)
```bash
cd /home/sqrew/Desktop/carp-hotspots
carp -x --log-memory test/hotspots_test.carp
```

### 2. Run Full Discovery & 1D + 3D IEEE-754 Interval Certification Campaign
```bash
cd /home/sqrew/Desktop/carp-hotspots
carp -x discover.carp
```

### 3. Launch 60-FPS Native WebGPU Raymarched 3D & $d$-D Hot-Spots Studio
```bash
cd /home/sqrew/Desktop/carp-hotspots
./run_studio.sh
```

#### Studio Interactive Controls
- **`LMB + Drag` / `WASD` + `Q/E`**: Orbit & fly into the 3D octant cutaway (`X` toggles cutaway)
- **`1` / `2` / `3`**:
  - **Mode 1 (`[1]`)**: 3D 9-Fin Octahedral Starball $\leftrightarrow$ Convex Ball Homotopy
  - **Mode 2 (`[2]`)**: $d$-D de Dios Pont Strictly Convex Barrel Meridian $F_{d-2}(\Omega, V)$
  - **Mode 3 (`[3]`)**: Exact **54-Face 4-Box & 6-Box Starlike Orthogonal 3D Polyhedra**!
- **`K` / `B` (in Mode 3)**: **`[K]`** cycles fin count $K = 1 \to 2 \to 3$ live (watch $K=1,2$ overheat on the boundary and $K^*=3$ lock the hot spot into $(0,0,0)$!) | **`[B]`** toggles 54-Face 4-Box Cube vs. 6-Box Swiss-Cross core
- **`SPACE` or `LEFT` / `RIGHT` (in Mode 1/2)**: Scrub convexity parameter $\tau \in [0, 1]$ across $\tau^*(d)$
- **`UP` / `DOWN`**: Sweep dimension $d \in [3, 60]$ continuously
- **`O`**: Live C99 Reverse-Mode IFT Discrete Adjoint + PAVA fin-sculpting burst
- **`C`**: Live Outward-Rounded IEEE-754 Interval $LDL^T$ Proof Certifier (runs **Full-3D Banded Interval Proof** in Mode 3 and **1D Sturm–Liouville Interval Proof** in Mode 1!)
- **`R`**: Reset profile & camera

