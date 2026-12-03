# runBEM: Blade Element Momentum model for wind turbines

[![Open in MATLAB Online](https://www.mathworks.com/images/responsive/global/open-in-matlab-online.svg)](https://matlab.mathworks.com/open/github/v1?repo=USERNAME/runBEM&file=documentation.mlx)

A minimal Blade Element Momentum (BEM) code in MATLAB.

## Summary

A short, self-explaining MATLAB implementation of the steady Blade Element Momentum (BEM) theory, written for teaching wind turbine aerodynamics in the course [ENERGI321](https://www.uib.no/en/course/ENERGI321) at the University of Bergen (UiB).

The code computes the power, thrust and torque of a wind turbine rotor, and the coefficients $C_P$, $C_T$ and $C_Q$, for a given mean wind speed. It is inspired by AeroDyn (OpenFAST) but does not aim to reproduce it exactly. The goal is a compromise between realistic results and a code that students can read from top to bottom.

Two reference turbines are included:

- the IEA 15 MW offshore reference wind turbine (folder `15MW`)
- the NREL 5 MW reference wind turbine (folder `5MW`)

## Content

```
.
├── documentation.mlx  live script: theory, example and plots
├── example.m          script: power curve, coefficients and plots
├── runBEM.m           function: control strategy + BEM model
├── 15MW/
│   ├── turbine.txt                           turbine parameters
│   ├── IEA-15-240-RWT_AeroDyn15_blade.dat    blade geometry
│   └── Airfoils/                             50 airfoil tables
└── 5MW/
    ├── turbine.txt                           turbine parameters
    ├── NRELOffshrBsline5MW_AeroDyn_blade.dat blade geometry
    └── Airfoils/                             8 airfoil tables
```

## Requirements

- MATLAB R2019b or newer (the code uses an `arguments` block and `tiledlayout`).
- No toolbox is needed.
- The `Name=Value` syntax used in the examples below requires R2021a or newer. With older versions, write `'Name', value` instead, e.g. `runBEM(9, '15MW', 'TipLoss', false)`.

## Quick start

Two equivalent entry points are provided:

- `documentation.mlx` is a MATLAB live script with the theory, the equations, the code and the figures in one document. Open it in MATLAB, or click the *Open in MATLAB Online* button above (a free MathWorks account is enough to use MATLAB Online). GitHub cannot display `.mlx` files.
- `example.m` is the same calculation as a plain MATLAB script.

Run `documentation.mlx` or `example.m`. For each wind speed between 3 and 25 m/s, it calls `runBEM` and plots:

- the power curve,
- $C_P$, $C_T$ and $C_Q$,
- the rotor thrust,
- the tip-speed ratio, rotor speed and pitch angle,
- the axial induction factor and the angle of attack along the blade for a few wind speeds.

The turbine is chosen at the top of the script:

```matlab
turbine = '15MW';   % or '5MW'
U = 3:0.5:25;       % mean wind speeds (m/s)
for ii = 1:numel(U)
    data(ii) = runBEM(U(ii), turbine);
end
plot([data.meanU], [data.P]/1e6)   % power curve (MW)
```

`data` is a structure array, so `[data.P]` collects the power of all wind speeds in one vector.

## Using runBEM

```matlab
data = runBEM(U)                      % IEA 15 MW (default turbine)
data = runBEM(U, turbine)             % turbine = name of the turbine folder
data = runBEM(U, turbine, Name=Value) % change an option
```

### Examples

Impose the rotor speed and the pitch angle instead of using the control strategy:

```matlab
data = runBEM(8, '5MW', RPM=9.871, pitch=0);
```

Assess the effect of a correction at a fixed operating point:

```matlab
d1 = runBEM(9, '15MW');                                         % all corrections
d2 = runBEM(9, '15MW', RPM=d1.RPM, pitch=d1.pitch, TipLoss=false); % no tip loss
fprintf('Power change without tip loss: %.1f %%\n', 100*(d2.P/d1.P - 1))
```

Power coefficient as a function of the tip-speed ratio, at zero pitch:

```matlab
U = 8;
d0 = runBEM(U, '15MW');
R  = d0.R;                                % rotor radius (m)
TSR = 6:0.5:12;
for k = 1:numel(TSR)
    RPM = TSR(k)*U/R * 60/(2*pi);
    d(k) = runBEM(U, '15MW', RPM=RPM, pitch=0);
end
plot(TSR, [d.Cp]); xlabel('TSR (-)'); ylabel('C_P (-)')
```

### Options

| Option | Default | Description |
|---|---|---|
| `RPM` | `NaN` | Imposed rotor speed (rpm). `NaN`: given by the control strategy |
| `pitch` | `NaN` | Imposed pitch angle (deg). `NaN`: given by the control strategy |
| `rho` | `1.225` | Air density (kg/m³) |
| `TipLoss` | `true` | Prandtl tip-loss factor |
| `HubLoss` | `true` | Prandtl hub-loss factor |
| `HighInd` | `true` | Buhl correction for high axial induction |
| `TanInd` | `true` | Include the tangential induction factor $a'$ |
| `AIDrag` | `true` | Include drag in the computation of $a$ |
| `TIDrag` | `true` | Include drag in the computation of $a'$ |
| `tol` | `1e-6` | Convergence tolerance on $a$ and $a'$ |
| `maxIter` | `500` | Maximum number of iterations |
| `relax` | `0.25` | Relaxation factor of the iterations |

### Outputs

| Field | Unit | Description |
|---|---|---|
| `turbine`, `Prated` | –, W | Turbine name and rated power |
| `meanU`, `RPM`, `pitch` | m/s, rpm, deg | Operating point |
| `TSR`, `R` | –, m | Tip-speed ratio and rotor radius |
| `P`, `T`, `Q` | W, N, N m | Power, thrust and torque |
| `Cp`, `Ct`, `Cq` | – | Power, thrust and torque coefficients |
| `r` | m | Radius of the blade elements |
| `a`, `ap` | – | Axial and tangential induction factors |
| `phi`, `alpha` | deg | Flow angle and angle of attack |
| `Cl`, `Cd` | – | Lift and drag coefficients |
| `F` | – | Prandtl loss factor |
| `dTdr`, `dQdr` | N/m, N | Thrust and torque per unit length (all blades) |
| `nIter`, `converged` | – | Number of iterations and convergence flag |

The spanwise outputs have one value per blade element. The blade files give the geometry at $N$ nodes, and the blade is divided into the $N-1$ elements between them (49 elements for the IEA 15 MW). Each element is represented by its mid-point, so that no element lies exactly at the hub or at the tip, where the Prandtl loss factor is zero.

## Method

### Control strategy

For each wind speed $U$, `runBEM` first chooses the operating point, as the turbine controller would do:

1. **Rotor speed.** The rotor keeps the optimal tip-speed ratio $\lambda_\mathrm{opt} = \Omega R / U$, within the minimum and rated rotor speeds.
2. **Pitch angle.**
   - Below rated power: the pitch angle between 0° and 10° giving the largest power (optimisation with `fminbnd`).
   - Above rated power: the pitch angle giving exactly the rated power (equation solved with `fzero`).

Each step calls the BEM model several times with different pitch angles.

### BEM model

For each blade element at radius $r$, with chord $c$, twist $\beta$ and pitch angle $\theta_p$, the induction factors $a$ and $a'$ are found by iteration (see e.g. Hansen, 2015, Chap. 6):

1. Start with $a = a' = 0$.
2. Flow angle and angle of attack:

```math
\phi = \arctan\left(\frac{(1-a)\,U}{(1+a')\,\Omega r}\right), \qquad \alpha = \phi - \beta - \theta_p
```

3. Read $C_l(\alpha)$ and $C_d(\alpha)$ in the airfoil table of the element, and compute the force coefficients normal and tangential to the rotor plane:

```math
C_n = C_l\cos\phi + C_d\sin\phi, \qquad C_\mathrm{tan} = C_l\sin\phi - C_d\cos\phi
```

4. Prandtl tip and hub loss factor, with $B$ the number of blades:

```math
F = \frac{2}{\pi}\arccos\left(e^{-f_\mathrm{tip}}\right)\cdot\frac{2}{\pi}\arccos\left(e^{-f_\mathrm{hub}}\right), \quad f_\mathrm{tip} = \frac{B}{2}\,\frac{R-r}{r\,|\sin\phi|}, \quad f_\mathrm{hub} = \frac{B}{2}\,\frac{r-R_\mathrm{hub}}{R_\mathrm{hub}\,|\sin\phi|}
```

5. New induction factors from momentum theory, with the local solidity $\sigma = Bc/(2\pi r)$:

```math
a = \left(\frac{4F\sin^2\phi}{\sigma C_n} + 1\right)^{-1}, \qquad a' = \left(\frac{4F\sin\phi\cos\phi}{\sigma C_\mathrm{tan}} - 1\right)^{-1}
```

   Momentum theory is not valid for high induction (turbulent wake state). Where the local thrust coefficient $C_{T,\mathrm{loc}} = \sigma(1-a)^2 C_n / \sin^2\phi$ exceeds $0.96F$, Buhl's empirical relation is used instead (Buhl, 2005):

```math
a = \frac{18F - 20 - 3\sqrt{C_{T,\mathrm{loc}}\,(50-36F) + 12F(3F-4)}}{36F - 50}
```

6. Update with relaxation, $a \leftarrow a + \omega\,(a_\mathrm{new} - a)$ with $\omega = 0.25$, and repeat from step 2 until $a$ and $a'$ change by less than the tolerance.

Once converged, the loads per unit length on one blade are

```math
p_N = \tfrac{1}{2}\rho W^2 c\, C_n, \qquad p_T = \tfrac{1}{2}\rho W^2 c\, C_\mathrm{tan}, \qquad W^2 = \left((1-a)U\right)^2 + \left((1+a')\Omega r\right)^2
```

and the rotor thrust, torque, power and coefficients are

```math
T = B\sum p_N\,\Delta r, \qquad Q = B\sum p_T\, r\,\Delta r, \qquad P = Q\,\Omega
```

```math
C_P = \frac{P}{\tfrac{1}{2}\rho\pi R^2 U^3}, \qquad C_T = \frac{T}{\tfrac{1}{2}\rho\pi R^2 U^2}, \qquad C_Q = \frac{Q}{\tfrac{1}{2}\rho\pi R^2 U^2 R}
```

The drag is always included in the loads. The options `AIDrag` and `TIDrag` only control whether it is included in the computation of $a$ and $a'$.

### Simplifications compared with AeroDyn

- Steady flow: one BEM solution per operating point, no time simulation.
- No tower influence, no yaw, no shaft tilt, no precone, no blade deflection.
- One airfoil table per blade section (no Reynolds number effect, no unsteady aerodynamics).
- The rated power is applied to the aerodynamic power (no generator losses).

## Turbine folders

A turbine folder contains three items:

1. `turbine.txt`, with the turbine parameters. One `name = value` per line, and `%` starts a comment:

   ```
   name      = IEA 15 MW
   bladeFile = IEA-15-240-RWT_AeroDyn15_blade.dat   % blade geometry (AeroDyn format)
   B         = 3        % number of blades (-)
   Rhub      = 3.97     % hub radius (m)
   TSRopt    = 9        % optimal tip-speed ratio (-)
   RPMmin    = 5        % minimum rotor speed (rpm)
   RPMrated  = 7.56     % rated rotor speed (rpm)
   Prated    = 15e6     % rated aerodynamic power (W)
   ```

2. The blade geometry file named in `turbine.txt`, in AeroDyn v15 format. The columns used are the span position (`BlSpn`), the twist (`BlTwist`), the chord (`BlChord`) and the airfoil number (`BlAFID`).

3. A folder `Airfoils` with one airfoil table per file, in AeroDyn v15 format (columns: angle of attack, $C_l$, $C_d$, $C_m$). Airfoil number $k$ in the blade file is the $k$-th file of the folder in alphabetical order. This is why the 5 MW airfoil files are numbered `01_` to `08_`.

To add a new turbine, create a new folder with these three items and call `runBEM(U, 'folderName')`. The folder must be next to `runBEM.m`.

The turbine files are read at the first call of `runBEM` and kept in memory for the next calls. They are read again when the turbine changes. If you edit the files of a turbine, type `clear runBEM` before running again.

## Validation

- **NREL 5 MW.** The BEM model was compared with 85 AeroDyn simulations (steady airfoil aerodynamics, no tower influence) between 4 and 25 m/s, with the same rotor speeds and pitch angles. After accounting for the 5° shaft tilt and 2.5° precone used in the AeroDyn simulations, the power differs by about 1% below rated wind speed and by less than 2% above.
- **IEA 15 MW.** With the control strategy of `turbine.txt`, the maximum power coefficient is $C_P \approx 0.495$ at $\lambda = 9$, and the rated power is reached at about 10.3 m/s. The rated wind speed of the reference turbine is 10.59 m/s (Gaertner et al., 2020). The difference comes mainly from the rated power being applied here to the aerodynamic power rather than to the electrical power.

## References

- Buhl, M. L. (2005). *A new empirical relationship between thrust coefficient and induction factor for the turbulent windmill state*. NREL/TP-500-36834, National Renewable Energy Laboratory.
- Gaertner, E., et al. (2020). *IEA Wind TCP Task 37: Definition of the IEA 15-Megawatt Offshore Reference Wind Turbine*. NREL/TP-5000-75698, National Renewable Energy Laboratory. https://doi.org/10.2172/1603478
- Hansen, M. O. L. (2015). *Aerodynamics of Wind Turbines* (3rd ed.). Routledge.
- Jonkman, J., Butterfield, S., Musial, W., & Scott, G. (2009). *Definition of a 5-MW Reference Wind Turbine for Offshore System Development*. NREL/TP-500-38060, National Renewable Energy Laboratory.
- Moriarty, P. J., & Hansen, A. C. (2005). *AeroDyn Theory Manual*. NREL/TP-500-36881, National Renewable Energy Laboratory.
