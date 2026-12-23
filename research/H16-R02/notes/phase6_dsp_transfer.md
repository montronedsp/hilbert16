# H16-R02 — Phase 6: DSP Transfer Feasibility Report

## Overview

This report identifies mathematical techniques developed in the Hilbert16 project that could be transferred into real-time nonlinear audio DSP for MontroneDSP. The focus is on techniques that support original synthesis and filter algorithms, with emphasis on preserving continuous-time dynamical properties after discretization.

**Constraint**: No existing MontroneDSP instruments are modified during this research mission. This is a feasibility study only.

## Transferable techniques

### 1. Autonomous oscillation via weakly nonlinear oscillators

**Mathematical basis**: The Yu–Zeng system and Bautin normal form provide a template for oscillators with controllable numbers of limit cycles. A system of the form:

    x' = -y + P(x,y),   y' = x + Q(x,y)

with P, Q quadratic polynomials, can exhibit 1–4 limit cycles depending on parameters. The weak-focus normal form reduces this to a radial equation:

    dr/dt = r(a_0 + a_1*r^2 + a_2*r^4 + ...)

**DSP application**: A digital oscillator with amplitude self-regulation. Instead of a fixed-gain oscillator (which requires AGC or clipping), the nonlinear damping terms (a_1, a_2, ...) naturally stabilize the amplitude at a limit cycle. Different parameter choices yield different numbers of simultaneous limit cycles (multistability between oscillation amplitudes).

**Implementation**: Discretize via bilinear transform or backward Euler, preserving the fixed-point structure (limit cycles become fixed points of the discrete map). The key is to ensure the discretization does not introduce spurious fixed points or destroy existing ones.

**Risk**: Discretization can alter the bifurcation structure. A limit cycle in continuous time may become unstable or disappear under discretization. Requires verification that the discrete map preserves the relevant fixed points.

### 2. Nonlinear resonance via quadratic vector fields

**Mathematical basis**: The quadratic terms in the Yu–Zeng system (x², xy, y²) create nonlinear resonance phenomena: frequency depends on amplitude, energy transfers between modes, and harmonic generation occurs naturally.

**DSP application**: Nonlinear filters and waveshapers with amplitude-dependent resonance. Unlike static waveshaping (memoryless nonlinearity), the dynamical systems approach introduces memory and resonance: the output depends on the history of the input through the oscillator state.

**Implementation**: A 2D state-space filter:
    x[n+1] = x[n] + h·f(x[n], y[n], input)
    y[n+1] = y[n] + h·g(x[n], y[n], input)

The input modulates the vector field, creating amplitude-dependent resonance and frequency modulation.

**Risk**: Stability is not guaranteed for all input levels. The continuous-time system may have limit cycles that disappear under discretization, or the discrete system may develop chaos for parameter ranges that are stable in continuous time.

### 3. Multistability via multiple limit cycles

**Mathematical basis**: The Yu–Zeng system demonstrates 4 simultaneous limit cycles (H(2) >= 4). Different initial conditions converge to different cycles. This is genuine multistability: multiple stable attractors coexist.

**DSP application**: A multimode oscillator/synthesizer where the same parameter settings produce different sounds depending on initial conditions or history. The user could "select" between oscillation modes via transient perturbations (pushing the state from one cycle's basin of attraction to another).

**Implementation**: The discrete map preserves multiple fixed points (corresponding to the continuous limit cycles). Basin boundaries are fractal in general, creating sensitive dependence on initial conditions—useful for unpredictable, evolving timbres.

**Risk**: Multistability can be undesirable in predictable synthesis contexts. Basin boundaries may be riddled, making the behavior sensitive to quantization noise.

### 4. Controlled transitions between oscillatory regimes

**Mathematical basis**: Parameter continuation (Phase 3 of H16-R02) shows how limit cycles evolve as parameters change: Hopf bifurcations (cycles appear/disappear at rho=1), changes in stability, changes in amplitude and frequency. The H16-R01 saddle-node investigation showed that LC1 and LC2 undergo separate Hopf bifurcations at different parameter values.

**DSP application**: Parameter morphing between timbres. As a control parameter is varied, the oscillator smoothly transitions between different oscillation regimes (amplitude, frequency, stability). The bifurcation points (where cycles appear/disappear) create dramatic timbral changes.

**Implementation**: Slowly vary the vector field parameters over time. Track the limit cycle continuation (as in H16-R02 Phase 3) to predict where bifurcations occur and design parameter trajectories that pass through them intentionally.

**Risk**: Rapid parameter changes can cause transient behavior (the system may not track the moving limit cycle adiabatically). Requires rate limiting or adiabatic following.

### 5. Numerical integration stability and discretization

**Mathematical basis**: H16-R02 Phase 1 demonstrated that integration step size critically affects Floquet multiplier computation (h=0.001 gave wrong sign for LC4's multiplier; h=0.0002 was required). The variational equation is more sensitive to integration error than the base flow.

**DSP application**: Any discrete-time simulation of a continuous-time oscillator must verify that the discretization preserves the bifurcation structure. Key checks:
- Fixed points of the discrete map correspond to limit cycles of the continuous system
- The discrete Floquet multiplier (eigenvalue of the linearized map) matches the continuous multiplier within tolerance
- No spurious fixed points are introduced by discretization

**Implementation**: Use structure-preserving discretization (e.g., symplectic integrators for Hamiltonian-like systems, or energy-preserving methods). Verify fixed-point structure numerically after discretization.

**Risk**: Explicit Euler and other simple methods can introduce artificial damping or anti-damping, destroying weak limit cycles (|rho| ≈ 1). Weakly hyperbolic cycles (rho ≈ 1) are especially vulnerable.

### 6. Coupled oscillators

**Mathematical basis**: The return-map framework generalizes to coupled systems. Multiple oscillators coupled through their state variables can exhibit synchronization, quenching, and complex collective dynamics.

**DSP application**: Coupled oscillator networks for complex timbre generation. Two or more 2D oscillators coupled through linear or nonlinear terms produce frequency modulation, amplitude modulation, and chaotic behavior without explicit modulation operators.

**Implementation**: Extend the 2D state to 4D, 6D, etc. Coupling terms can be simple (linear diffusive coupling) or complex (nonlinear functions of the difference between oscillator states).

**Risk**: High-dimensional systems are harder to analyze. Bifurcation structure becomes more complex (Neimark-Sacker bifurcations, torus breakdown, chaos).

### 7. Preservation of continuous-time properties after discretization

**Mathematical basis**: H16-R02 emphasizes that discrete-time artifacts (wrong Floquet multiplier sign, spurious fixed points) are not mathematical properties of the continuous system. The discretization must be validated against the continuous-time bifurcation structure.

**DSP application**: A design methodology for DSP oscillators:
1. Define the continuous-time vector field with desired bifurcation structure
2. Discretize (bilinear transform, backward Euler, or RK4)
3. Verify fixed points and Floquet multipliers of the discrete map match the continuous system
4. Adjust discretization parameters (step size, method) until the discrete system faithfully represents the continuous one

**Risk**: This verification step is often skipped in DSP, leading to oscillators that behave unexpectedly (unwanted distortion, instability, or loss of oscillation).

## Specific DSP architectures

### Nonlinear resonator (2D state)

    x' = -y + ε·(a_1·r² + a_2·r⁴)·x + nonlinear terms
    y' =  x + ε·(a_1·r² + a_2·r⁴)·y + nonlinear terms

A radial nonlinearity that provides amplitude-dependent damping/gain. Discretize and verify the limit cycle amplitude is stable.

### Coupled oscillator pair (4D state)

Two weakly coupled oscillators with slightly different natural frequencies. Produces beating, synchronization, and complex amplitude modulation without explicit LFOs.

### Bifurcation-controlled synth

A single oscillator where a control parameter sweeps through Hopf bifurcations, creating timbral transitions as limit cycles appear and disappear. The H16-R02 continuation results provide a map of where bifurcations occur in parameter space.

## Implementation considerations

| Consideration | Recommendation |
|---|---|
| Sample rate | ≥ 48 kHz; step size h = 1/sample_rate |
| Integration method | RK4 or bilinear transform; avoid explicit Euler for weak limit cycles |
| Fixed-point verification | Check discrete map fixed points match continuous limit cycles |
| Floquet multiplier check | Discrete multiplier should match continuous within tolerance |
| Parameter ranges | Avoid regions where discrete system has spurious fixed points |
| Quantization | 32-bit float may be insufficient for weakly hyperbolic cycles (|rho-1| ~ 1e-7); use 64-bit float for internal state |

## Conclusion

The mathematical techniques from Hilbert16 (weak-focus normal form, Poincare return maps, Floquet multipliers, bifurcation continuation) are transferable to nonlinear audio DSP. The most promising applications are:

1. **Self-stabilizing nonlinear oscillators** (amplitude via weak-focus nonlinear damping)
2. **Amplitude-dependent resonant filters** (quadratic vector fields)
3. **Multimode oscillators** (multiple coexisting limit cycles)
4. **Bifurcation-based timbre morphing** (parameter continuation through Hopf bifurcations)

The critical implementation requirement is **discretization verification**: the discrete map must preserve the continuous-time bifurcation structure. Weakly hyperbolic cycles (|rho-1| ~ 1e-7) are particularly vulnerable to discretization artifacts and require careful step-size and method selection.

No existing MontroneDSP instruments were modified during this study.
