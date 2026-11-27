# Stochastic Single-Neuron and Population Dynamics: Integrate-and-Fire & Fokker–Planck Simulations

This repository contains a Jupyter Notebook implementing numerical simulations of stochastic neuronal dynamics at both the single-cell and population levels. It covers correlated synaptic input modeling via an Ornstein–Uhlenbeck (OU) process, single-neuron membrane potential integration using Integrate-and-Fire (IF) models, and probability density evolution via the 1D Fokker–Planck equation.

## Scientific Scope & Implemented Models

### 1. Ornstein–Uhlenbeck (OU) Input Process (`OU`)

Models temporally correlated, mean-reverting noisy synaptic input current $I(t)$ using an Euler–Maruyama discretization:

$$
\tau_c \, dI(t) = [I_0 - I(t)] \, dt + \tau_c \sigma \, dW(t)
$$

where $\tau_c$ is the correlation time constant, $I_0$ (`mu`) is the asymptotic mean current, $\sigma$ is the noise amplitude, and $dW(t) \sim \mathcal{N}(0, dt)$ is a Wiener process increment.

### 2. Integrate-and-Fire (IF) Neuron Models (`LIF`, `QIF`)

- **Leaky / Linear Integrate-and-Fire (`LIF`):**

  $$
  \tau_{\text{if}} \frac{dV(t)}{dt} = -(V(t) - V_{\text{rest}}) + I_{\text{ext}}(t)
  $$

  Integrated via explicit Forward Euler (`forward_euler_step`) with a hard spike threshold ($V \ge V_{\text{th}}$) and instantaneous reset ($V \leftarrow V_{\text{rest}}$).

- **Quadratic Integrate-and-Fire (`QIF`):**

  Provides the derivative functor:

  $$
  \frac{dV}{dt} = \frac{1}{\tau_{\text{if}}}(V^2 - V_{\text{rest}} + I_{\text{ext}})
  $$

  for nonlinear spike-generating dynamics (defined for reference/extension; not yet executed in the simulation loop).

### 3. Fokker–Planck Population Density Dynamics

Models the time evolution of the membrane potential probability density $P(V,t)$ across an ensemble of uncoupled LIF neurons driven by white-noise current (mean $I_0$, diffusion $\frac{1}{2}\sigma^2$):

$$
\frac{\partial P(V,t)}{\partial t}
=
-\frac{\partial}{\partial V}
\left[
\left(
\frac{-(V-V_{\text{rest}})+I_0}{\tau}
\right)P(V,t)
\right]
+
\frac{\sigma^2}{2}
\frac{\partial^2 P(V,t)}{\partial V^2}
$$

- **Initial Condition:** Normalized Gaussian distribution centered at $V = -60\,\text{mV}$.
- **Numerical Scheme:** Explicit Forward Euler in time ($dt = 10^{-4}\,\text{ms}$) combined with second-order central finite-difference stencils (`scipy.ndimage.convolve1d`) over a discretized voltage grid ($V \in [-70,-40]\,\text{mV}$, $N = 300$ grid points), followed by non-negativity clipping and numerical renormalization ($\sum P(V)\,\Delta V = 1$) at each time step.

## Default Simulation Parameters

| Module | Parameter | Symbol / Variable | Default Value |
| :--- | :--- | :--- | :--- |
| **Single-Cell LIF + OU** | Initial / Reset voltage | `v0`, `v_rest` | $-65\,\text{mV}$ |
| | Spike threshold | `v_th` | $-50\,\text{mV}$ |
| | Membrane / OU time constants | `tau_if`, `tau_ou` | $10\,\text{ms}$ |
| | OU mean / noise std | `mu`, `sigma` | $5.0$, $10.0$ |
| | Duration / Time step | `t_max`, `dt` | $200\,\text{ms}$, $10^{-4}\,\text{ms}$ |
| **Fokker–Planck PDE** | Voltage domain / Grid size | `V_reset`, `V_threshold`, `n_neurons` | $[-70,-40]\,\text{mV}$, $300$ |
| | Resting potential / Time constant | `resting_potential`, `tau` | $-60\,\text{mV}$, $8.0\,\text{ms}$ |
| | Mean input / Noise std | `I0`, `sigma` | $15.0$, $3.0$ |
| | Duration / Time step | `t_max`, `dt` | $10\,\text{ms}$, $10^{-4}\,\text{ms}$ |

## Visualizations Generated

1. **Single-Neuron Voltage Trace:** Membrane potential $V(t)$ over $200\,\text{ms}$ with shaded vertical bands marking threshold-crossing spike times.
2. **Initial & Stationary Probability Densities:** $P(V,0)$ and $P(V,t_{\max})$ plotted across the voltage domain.
3. **Spatiotemporal Density Heatmap:** 2D evolution of $P(V,t)$ across voltage and time steps.

## Requirements & Usage

- **Dependencies:** `numpy`, `scipy`, `matplotlib`, `jupyter`
- **Execution:** Launch Jupyter (`jupyter notebook`) and run all cells sequentially.
- **Computational Cost:** With $dt = 10^{-4}$, the single-cell loop executes $2 \times 10^6$ steps and the PDE loop executes $10^5$ steps.

## Key References

- Uhlenbeck, G. E., & Ornstein, L. S. (1930). On the theory of the Brownian motion. *Physical Review*, 36(5), 823–841.
- Risken, H. (1989). *The Fokker–Planck Equation: Methods of Solution and Applications*. Springer.
- Brunel, N., & Hakim, V. (1999). Fast global oscillations in networks of integrate-and-fire neurons with low firing rates. *Neural Computation*, 11(7), 1621–1671.
