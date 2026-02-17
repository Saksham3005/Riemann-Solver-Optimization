# Riemann-Solver-Optimization

## 📌 Overview

This repository contains implementations and optimization studies of various **Riemann solvers** used in Computational Fluid Dynamics (CFD).

Riemann solvers are essential components of finite volume methods for solving hyperbolic conservation laws such as the Euler equations. This project focuses on analyzing solver performance, accuracy, stability, and computational efficiency.

The goal of this repository is to:
- Implement different Riemann solvers
- Compare their behavior in shocks, rarefactions, and contact discontinuities
- Benchmark them against exact solutions
- Study optimization strategies for improving solver performance

---

## 🧠 Background

A Riemann problem is an initial value problem with piecewise constant data separated by a discontinuity. Riemann solvers compute the flux at cell interfaces in Godunov-type numerical schemes.

This repository may include:

- Exact Riemann Solver
- Roe Solver
- HLL Solver
- HLLC Solver
- Rusanov (Local Lax-Friedrichs) Solver

---

## 📂 Repository Structure

Riemann-Solver-Optimization/
│
├── solver_functions/ # Modular implementations of solvers
├── test_cases/ # Test case definitions and exact solutions
├── main.py # Main driver script
├── optimization.py # Optimization utilities (if included)
└── README.md # Project documentation

## ⚙️ Requirements

- Python 3.7+
- NumPy
- Matplotlib

Install dependencies:

```bash
pip install numpy matplotlib
```
▶️ Running the Project

To run the main simulation:
```bash
python main.py
```

