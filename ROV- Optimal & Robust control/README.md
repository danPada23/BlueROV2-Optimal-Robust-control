# BlueROV2 Optimal & Robust Control

This repository contains MATLAB and Simulink code for the simulation and control of a Remotely Operated Vehicle (ROV), specifically modeled around the **BlueROV2** dynamics. The core objective of this project is to tackle the **Station Keeping** problem under realistic environmental disturbances.

## 1. Overview & The Station Keeping Problem

**Station Keeping** is a critical operation for underwater vehicles. The goal is to maintain a fixed position and attitude (e.g., hovering at a specific depth and location) despite the presence of continuous environmental disturbances such as ocean currents and waves. 

Without an active control system, the ROV is completely at the mercy of the ocean. Waves act as periodic forces and torques, while currents introduce a constant drift. As demonstrated below, in **Open Loop** (no control), the ROV rapidly drifts away from the target origin, spinning and translating indefinitely.

### The Problem (Open Loop Simulation)
Below is a simulation of the BlueROV2 in Open Loop under **Sea State 1** (Calm Sea). Notice how the position and attitude errors diverge almost immediately.



https://github.com/user-attachments/assets/eaf17936-9be9-498e-ba6c-12a1035f821f



---

## 2. The BlueROV2 Model & 3D Simulator

### ROV Dynamics and Kinematics
The mathematical model of the BlueROV2 follows the standard Fossen equations for marine craft. The state of the vehicle is defined by its position/attitude $\eta = [x, y, z, \phi, \theta, \psi]^T$ in the earth-fixed frame, and its velocities $\nu = [u, v, w, p, q, r]^T$ in the body-fixed frame.

**Kinematic Equation:**

```math
\dot{\eta} = J(\eta)\nu
```

**Dynamic Equation:**

```math
M \dot{\nu} + C(\nu)\nu + D(\nu)\nu + g(\eta) = \tau + w
```

Where $M$ is the inertia matrix, $C(\nu)$ is the Coriolis matrix, $D(\nu)$ is the hydrodynamic damping, $g(\eta)$ are the restoring forces (buoyancy/gravity), $\tau$ are the thruster control inputs, and $w$ represents the environmental disturbances.

### Coordinate System
<p align="center">
  <img src="docs/immagine_rov.png" alt="ROV Coordinates" style="max-width: 80%;">
</p>

### Innovation: Native 3D Simulator
A key innovation in this repository is the **Custom 3D Simulator** built entirely in MATLAB (`run_rov_3d.m`). Instead of relying solely on static 2D plots, this tool takes the simulated state matrices and disturbance inputs to render an interactive 3D physics environment. It dynamically loads a realistic `.stl` mesh of the BlueROV2, rendering translations and rotations natively. This allows for immediate visual validation of the station keeping performance under waves.

---

## 3. LTI Optimal Control

To reject these disturbances, we synthesize several Linear Time-Invariant (LTI) controllers. The script `scripts/LTIControl.m` provides an interactive suite to test the following control laws:

*   **State Feedback (Pole Placement)**: $u = -Kx$. Places the closed-loop poles in desired locations.
*   **Linear Quadratic Regulator (LQR)**: Solves an optimal control problem to minimize the cost functional:
    
    ```math
    J = \int_0^\infty (x^T Q x + u^T R u) dt
    ```

*   **Linear Quadratic Gaussian (LQG)**: Combines the LQR with a Kalman Filter to optimally estimate states when the system is subjected to Gaussian noise.
*   **$H_2$ Optimal Control**: Minimizes the $H_2$ norm of the closed-loop transfer function from disturbances $w$ to regulated outputs $z$, optimizing the expected RMS value of the output.
    
    ```math
    \min_K ||T_{zw}||_2
    ```

*   **$H_\infty$ Optimal Control**: Minimizes the peak of the frequency response (the $H_\infty$ norm), ensuring the best possible attenuation of the worst-case disturbance energy.
    
    ```math
    \min_K ||T_{zw}||_\infty
    ```

*   **$L_1$ Optimal Control**: Minimizes the $L_1$ norm (the peak amplitude of the output for bounded disturbances), providing strict bounds on the maximum deviation in the time domain.
    
    ```math
    \min_K ||T_{zw}||_1
    ```

*   **Multi-Objective Control**: Uses Linear Matrix Inequalities (LMIs) to blend multiple specifications (e.g., minimizing $H_2$ norm while enforcing strict pole placement regions).

### Solution (H2 Control Simulation)
By applying an optimal controller (e.g., the static $H_2$ controller), the ROV successfully fights the turbulent waves and maintains its station with millimeter precision.



https://github.com/user-attachments/assets/686f85fb-2ace-451e-b26c-e9e01617783c



---

## 4. Robust Control & Parametric Uncertainty

### The Polytopic Uncertainty Problem
LTI controllers work flawlessly when the mathematical model perfectly matches reality. However, what happens if we add a heavy payload (altering the **Mass**), or if the water density/current changes (altering the **Coriolis** matrices)?

If the parameters change, an LTI controller might destabilize the ROV. We define an uncertain polytopic system with 4 extreme vertices representing $\pm 20\%$ variations in the Mass and Coriolis matrices:
*   **Vertex 1**: Mass $-20\%$, Coriolis $-20\%$
*   **Vertex 2**: Mass $-20\%$, Coriolis $+20\%$
*   **Vertex 3**: Mass $+20\%$, Coriolis $-20\%$
*   **Vertex 4**: Mass $+20\%$, Coriolis $+20\%$

### Robust Synthesis
The script `scripts/RobustControl.m` synthesizes Robust controllers ($H_\infty$, $H_2$, $L_1$) using LMI frameworks to find a **single** control matrix $K$ that can simultaneously stabilize all 4 vertices, guaranteeing performance no matter what the real parameters are within that bound.

By running the script, you can view the 2D plots comparing the trajectories of all 4 vertices in both Open Loop (unregulated) and Robustly Controlled scenarios. Additionally, if desired, you can launch the 3D Simulator to visualize the behavior of any specific vertex under the worst-case scenario.

## Usage

1. Open MATLAB and navigate to the project root directory.
2. Run either `scripts/LTIControl.m` or `scripts/RobustControl.m`.
3. Configure your preferences directly at the top of the scripts (`control_choice`, `sea_state`, etc.).
4.  Configure the user settings at the top of the script (e.g., `control_choice`, `sea_state`, `show_3D_simulation`).
5.  Run the script to execute the simulation, view the performance plots, and launch the 3D visualization.

## Dependencies

*   MATLAB (tested on recent versions)
*   Simulink
*   Robust Control Toolbox
*   Control System Toolbox
*   **YALMIP**: Una libreria esterna obbligatoria per impostare le LMI.
*   **SeDuMi** (o un altro solver LMI supportato): Necessario per risolvere le LMI definite con YALMIP. Senza questi pacchetti la sintesi robusta e multi-obiettivo non funzionerà.
