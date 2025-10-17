# 1D Poisson Equation with Finite Difference Method (FDM)

## Overview

This notebook demonstrates the solution of the **1D Poisson equation** with **Dirichlet boundary conditions** using the **Finite Difference Method (FDM)**. The numerical solution is compared with the analytical solution, and the relative error is computed.

The notebook covers:

- Definition of the computational grid and source function
- Construction of the FDM linear system
- Solution of the system
- Error analysis
- Visualization of results

---

## Problem Statement

We aim to solve the 1D Poisson equation:

$$
-u''(x) = f(x), \quad x \in (0, L)
$$

with **Dirichlet boundary conditions**:

$$
u(0) = u(L) = 0
$$

and a source function:

$$
f(x) = \pi^2 \sin(\pi x)
$$

The exact analytical solution is:

$$
u(x) = \sin(\pi x)
$$

---

## Methodology

### 1. Grid and Function Definition

- The computational domain `[0, L]` is discretized into `N` points.
- Interior points are used to build the finite difference system.
- Source function `f(x)` and analytical solution `u_exact(x)` are defined for comparison.

### 2. Finite Difference Matrix Construction

- Central difference approximation for the second derivative is used:

$$
\frac{d^2 u}{dx^2} \approx \frac{u_{i-1} - 2 u_i + u_{i+1}}{h^2}
$$

- Matrix `A` and right-hand side vector `b` are constructed accordingly.

### 3. Solving the Linear System

- Solve $A u_\text{int} = b$ using `numpy.linalg.solve`.
- Include boundary conditions to get the full solution `u`.

### 4. Error Analysis

- Compute the **relative L2 error** between numerical and analytical solutions:

$$
\text{Relative L2 error} = \frac{\|\| u_\text{num} - u_\text{exact} \|\|_2}{\|\| u_\text{exact} \|\|_2}
$$

### 5. Visualization

- Plot numerical vs analytical solution.
- Plot the pointwise error.

---

## Usage

1. **Install dependencies**:

```bash
pip install numpy matplotlib
