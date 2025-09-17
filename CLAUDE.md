# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

This is a Rust crate for Attitude and Orbit Control Systems (AOCS), providing utilities for spacecraft dynamics and control including kinematics, estimation, control, and simulation.

## Key Architecture & Conventions

### Notation Conventions
- Rotation matrices (DCM - Direction Cosine Matrix) between frames use the notation `BN` where:
  - `BN` transforms vectors from inertial frame N to body frame B
  - `vector_in_B_frame = BN * vector_in_N_frame`
- Quaternions use the `(scalar, [vector])` format from the quaternion crate
- State vectors:
  - MRP (Modified Rodrigues Parameters): `Vector6` = `[mrp[0], mrp[1], mrp[2], omega[0], omega[1], omega[2]]`
  - Quaternion: `Vector7` = `[q_scalar, q_vec[0], q_vec[1], q_vec[2], omega[0], omega[1], omega[2]]`

### Module Structure
- `kinematics`: Rotation representations and conversions (Euler angles, DCM, quaternions, MRP)
- `kinetics`: Rigid body dynamics equations
- `control`: Controllers implementing `MRPController` or `QuatController` traits
- `simulation`: RK4 simulators for attitude dynamics
- `estimation`: Attitude estimation algorithms (TODO)
- `plotting`: Visualization using gnuplot
- `math`: Mathematical utilities and type definitions

## Development Commands

```bash
# Build the project
cargo build

# Run tests
cargo test

# Run a specific test
cargo test test_name

# Run linting
cargo clippy

# Format code
cargo fmt

# Run examples (e.g., quaternion detumble simulation)
cargo run --example quat_detumble
cargo run --example mrp_detumble
cargo run --example quat_free_body
cargo run --example mrp_free_body
```

## Key Implementation Patterns

### Controllers
Controllers must implement either `MRPController` or `QuatController` trait:
```rust
pub trait MRPController {
    fn control_torque(&self, time: f64, state: &Vector6) -> Vector3<f64>;
}
```

### Simulations
Simulations use RK4 integration with configurable time step, duration, inertia matrix, initial conditions, control law, and disturbance torque functions.