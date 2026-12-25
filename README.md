# Stable Ballistic Cycler Analysis in the Three-Body Problem

Inspired by the paper *"Stable Ballistic Prograde Cyclers in the Three-Body Problem"* by Shane D. Ross and Michael Roberts-Tsoukkas, this repository contains a stability and controllability analysis of stable ballistic cyclers conducted as an independent study with Professors Phillip Yecko and Dirk Luchtenburg at The Cooper Union.

Using MATLAB, I replicated the paper's algorithm to generate stable symmetric cyclers—given a Jacobi constant ($C$) and mass ratio ($\mu$)—for a massless particle in the presence of two massive bodies within the Circular Restricted Three-Body Problem (CR3BP) co-rotating frame.

---

## Repository Overview

*(Note: AI tools were utilized to streamline code development and formatting.)*

* **`Cyclers.m`**: A 4th-order Runge-Kutta (RK4) ODE solver that computes the trajectory of the massless body given initial conditions and system parameters.
* **`Jacobi_Determination_Cyclers.m`**: Replicates the paper's manifold-intersection algorithm to compute candidate initial conditions that generate stable symmetric cyclers.
* **`Cycler_Stability.m`**: Evaluates cycler stability by applying velocity perturbations at test points along the orbit and measuring the resulting maximum trajectory deviations.
* **`Cycler_Control.m`**: Implements a modified feedforward/feedback thrust control scheme to achieve orbital transfer and maintain cycler stability in the presence of external disturbances and noise.

---

## Example MATLAB Outputs

### 1. Candidate Initial Conditions
Given a mass ratio of $\mu = 0.125$ and a valid Jacobi constant of $C = 3.2$, the algorithm determines a candidate range of initial conditions ($x_0$ and $\dot{y}_0$) for a stable symmetric cycler via manifold intersection:

<img width="956" height="529" alt="Manifold Intersection for Candidate Initial Conditions" src="https://github.com/user-attachments/assets/01cec314-ec5e-4dec-b9b7-94051c74d85b" />

### 2. Discovered Stable Cycler
After testing initial conditions within the calculated range (via manual parameter sweeps in lieu of Newton-Raphson), a unique stable symmetric cycler was identified at $x_0 = -0.8475$:

<img width="771" height="529" alt="Discovered Stable Symmetric Cycler" src="https://github.com/user-attachments/assets/ea6bf1a8-8628-416b-8280-dd9f84ae3cea" />

### 3. Perturbation & Stability Verification
To verify the orbital stability proposed in the paper, test points along the cycler were subjected to velocity perturbations and simulated over a short time interval. Recording the maximum deviation for each point produces the stability contour map below:

<img width="978" height="260" alt="Stability Perturbation Parameters" src="https://github.com/user-attachments/assets/ee5cd6e0-3590-4b4b-839c-a389da1d0230" />

<img width="857" height="530" alt="Cycler Stability Deviation Contour Map" src="https://github.com/user-attachments/assets/1a972fc7-5c54-4539-bb42-a3eaf86b9a1d" />

### 4. Orbital Transfer & Disturbance Rejection
With stability verified, a massless particle was initialized in a circular orbit around one of the primary masses in the co-rotating frame. Using a saturated thrust control law under active disturbances, the particle was driven onto the system's symmetric stable cycler ($\mu = 0.001$, $C = 3.031605708907296$, $x_0 = -0.647047499999966$).

Below is the simulated transfer trajectory overlaid on the target cycler, followed by the corresponding saturated control inputs and disturbances:

<img width="819" height="490" alt="Controlled Transfer Trajectory onto Stable Cycler" src="https://github.com/user-attachments/assets/496f4e2f-c9a3-4898-b216-5ef4b887720f" />

<img width="973" height="234" alt="Control Simulation Parameters" src="https://github.com/user-attachments/assets/f6a9aaa4-da58-40ca-a37b-8f62a8fd1b59" />

<img width="978" height="260" alt="Saturated Control Inputs and Disturbances" src="https://github.com/user-attachments/assets/514fec92-469a-4bb9-be22-02bba859f383" />
