# Orbital Lab

Explore hydrogen orbitals in 3D, switch between real and complex wavefunctions, and see how interference changes the electron probability density. The viewer includes all 14 spatial states through $n = 3$ in each basis, covering 1s, 2s, 2p, 3s, 3p, and 3d.

**Open [index.html](index.html) locally in a WebGL-enabled browser.** Download or clone the repository first and keep the files together. The viewer runs offline with no build step, server, or external dependencies.

Each dot represents a possible outcome of a position measurement. Denser regions correspond to higher probability density. Rotation moves the camera around the cloud. The dots do not trace electron paths or probability current.

## Try an experiment

### Turn a ring into two lobes

1. Choose **Complex** and select **2p+1**. Rotate the view to look down the z axis. Notice how the phase colors wrap around the axis.
2. Click **Add orbital** and select **2p-1** for the second orbital. Set both coefficients to **Re = 1** and **Im = 0**.
3. In **Separated**, the two states have the same ring-shaped density when viewed along z. Their phases wind in opposite directions.
4. Switch to **Mix**. Interference produces two lobes along y, with the density of a real $2p_y$ orbital.
5. Change the second coefficient to **Re = −1**, keeping **Im = 0**. The lobes now point along x. Switch back to **Separated** to see why the relative sign matters only for the combined density.

### Find a radial node

Choose **Real**, select **2s** alone, and enable **Show wavefunction sign**. Under **Cross section**, choose **z = 0**. Look down the z axis and increase **Total dots**. The gap between the two colors marks a spherical node at $r = 2a_0$, where the wavefunction changes sign.

## Animate the phase

In **Complex** mode, press **Play** under **Wavefunction time**. **Pause** freezes the phase and **↺ t = 0** restores the initial coefficients. Camera rotation has separate controls.

Each orbital in shell $n$ gains a phase factor $e^{-i\omega_n t}$ with $\omega_n = 2\pi n^2/3$ radians per second. The display periods are 3 s, 0.75 s, and ⅓ s for shells 1, 2, and 3. This educational timing makes higher shells cycle faster. Physical hydrogen bound-state energies scale as $-1/n^2$.

- **Separated** cycles each orbital’s colors independently. Its probability density stays fixed.
- **Mix** adds the time-dependent amplitudes before calculating density. States in one shell share a phase factor and keep their shape. Try equal amounts of **1s0** and **2p0** from different shells to see the cloud shift between the two sides of the xy plane. The visible sample count fluctuates slightly as interference changes.

## Controls

| Control | What it does |
| --- | --- |
| Real | Uses familiar orbitals such as 2pₓ and 3dₓᵧ. Colors distinguish positive and negative wavefunction values. |
| Complex | Labels states by the quantum numbers $n$, $ℓ$, and $m$. The color wheel maps hue to the phase of the wavefunction. |
| Add orbital | Adds a distinct state in the current basis. Use × to remove an added state. |
| Cross section | Keeps one side of a plane or a thin slice around it. Move the plane with the slider. |
| Total dots | Sets the sample count for the entire cloud before clipping, from 5,000 to 120,000. |
| Camera | Drag to rotate, scroll or pinch to zoom, and use **Reset view** to restore the initial angle and zoom. |

Distances are measured in Bohr radii ($a_0$). A slice labeled **x = 0** keeps points with $-0.1a_0 < x < 0.1a_0$. The same half-width applies to y and z. A slice through a nodal plane can appear nearly empty.

## How the orbitals combine

Enter a signed real coefficient in **Real** mode or its real and imaginary parts in **Complex** mode. The viewer normalizes the coefficients internally so that $\sum_j |c_j|^2 = 1$. At least one coefficient must be nonzero.

**Separated** draws each orbital independently. The displayed percentages give the expected share of dots from each state. For example, coefficients 2 and 1 produce weights of 80% and 20%.

$$
\rho_{\mathrm{separated}}(\mathbf r) = \sum_j |c_j \psi_j(\mathbf r)|^2
$$

**Mix** adds the amplitudes before computing the probability density. The percentages still describe the basis weights. Each dot now samples the combined state, and its color shows the sign or phase of the sum.

$$
\rho_{\mathrm{mix}}(\mathbf r) = \left|\sum_j c_j \psi_j(\mathbf r)\right|^2
$$

In **Mix**, the large white dot marks the mean position of the full probability distribution. Cross sections and dot count leave it unchanged. During playback it follows the evolving density. If you zoom past it, an arrow at the edge points toward its location.

## Development

- [orbitals.js](orbitals.js) defines the hydrogen wavefunctions, normalizes the basis functions and coefficients, and samples the probability density.
- [viewer.js](viewer.js) handles the WebGL shaders, camera, clipping, and interactive controls.
- [index.html](index.html) and [style.css](style.css) define the interface and layout.

To run the [numerical tests](orbitals.test.cjs), use Node.js from the repository root.

```sh
node orbitals.test.cjs
```

The tests use a seeded random generator to check normalization, relative weights, phase, and interference. A successful run prints `Superposition checks passed`.
