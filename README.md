# Beta Mixture Model: EM and CEM Algorithms

## Overview

This project implements and compares the Expectation-Maximization (EM) and Classification Expectation-Maximization (CEM) algorithms for parameter estimation in a three-component Beta mixture model.

The project starts by defining a synthetic mixture of Beta distributions, simulating observations from it, and then estimating the mixture parameters using both algorithms.

## Goal

The main goal is to study how EM and CEM behave when estimating the parameters of a finite mixture model.

The project focuses on:

- Simulating data from a three-component Beta mixture distribution
- Visualizing the true mixture density and its components
- Implementing the CEM algorithm
- Implementing the EM algorithm
- Comparing the two procedures
- Evaluating clustering quality through classification accuracy, relative entropy, and an R-squared-type index

## Statistical Background

A finite mixture model assumes that the observed data are generated from a combination of multiple probability distributions.

In this project, each component follows a Beta distribution:

```math
Y \sim \sum_{j=1}^{3} p_j \text{Beta}(\alpha_j, \beta_j)
