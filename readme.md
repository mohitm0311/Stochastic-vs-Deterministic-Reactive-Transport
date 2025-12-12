# Mass Transport in Reactive Porous Media — Reaction–Diffusion Simulation

This repository contains a complete computational framework to model **diffusion–reaction phenomena** inside a **porous catalyst pellet**, applied to the **Haber–Bosch ammonia synthesis process**. The project combines both **deterministic analytical modelling** and **stochastic RDME-based simulations** to provide a comprehensive understanding of reactive transport in porous media.

---

## 🔍 Overview

Porous catalysts show complex coupling between **diffusion**, **adsorption**, **surface reactions**, and **desorption**.  
This project implements two complementary modelling approaches:

### **1. Deterministic Analytical Model (Case A)**
- Solves the steady-state **reaction–diffusion equation** in a spherical pellet.
- Uses pseudo–first-order kinetics (H₂ in excess).
- Computes:
  - Radial concentration profile \( C(r) \)
  - **Thiele modulus (Φ)**
  - **Effectiveness factor (η)**
  - Effect of external film resistance
- Produces a closed-form **sinh analytical solution** that serves as a benchmark.

### **2. Stochastic RDME + τ-Leap Model (Case B)**
- Implements the **Reaction–Diffusion Master Equation (RDME)** using concentric radial voxels.
- Uses a **τ-leap variant of Gillespie’s Stochastic Simulation Algorithm**.
- Captures:
  - Probabilistic molecular diffusion hops  
  - Langmuir–Hinshelwood adsorption, dissociation, hydrogenation, desorption  
  - Transient concentration evolution  
  - Molecular fluctuations (noise) inside the pellet  

---

## 🔬 Key Features

- Deterministic + stochastic modelling for **cross-validation**
- Full **Langmuir–Hinshelwood kinetics** for the Haber–Bosch mechanism
- RDME-based **spatially resolved diffusion**
- Time-resolved stochastic simulation
- Visualization scripts for:
  - Analytical vs stochastic concentration profiles
  - Effect of Thiele modulus
  - Coefficient of variation (noise scaling)
  - Transient diffusion–reaction behavior

---

## 📈 Scientific Insights

- Stochastic τ-leap simulation accurately matches the **mean analytical steady-state profile**.
- Higher Thiele modulus (Φ) leads to:
  - Strong diffusion limitation  
  - Core reactant depletion  
  - Increased stochastic fluctuations following Poisson noise scaling  
- Stochastic model reveals **molecular noise effects** that deterministic PDEs cannot capture.
- Captures **full transient response**, unlike analytical steady-state-only models.

---
## 🛠️ Tech Stack

- Python  
- NumPy  
- Matplotlib  
- Custom Gillespie τ-Leap SSA  
- RDME spatial discretization  

---

## 🚀 Future Work

- Multi-species stochastic diffusion (N₂, H₂, NH₃ together)  
- Non-isothermal pellet modelling with variable diffusivity  
- Full Langmuir–Hinshelwood reversible kinetics  
- Extension to 2D/3D porous structures  

---

## 📜 Authors

- **Mohit Mehto**, IIT Delhi  
- **Krish Dhawan**, IIT Delhi  
- **Vansh Mehta**, IIT Delhi  

---

If you find this project useful, consider giving it a ⭐ on GitHub!