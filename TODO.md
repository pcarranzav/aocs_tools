# TODO - Technical Debt and Future Work

## Extended Kalman Filter Implementation Plan

### Phase 1: Core EKF Framework - Detailed Implementation

#### 1.1 Type Definitions and State Representation
```rust
// State vector: [attitude (3), gyro_bias (3)] = 6 dimensions for error state
// Full state for quaternion: [q (4), gyro_bias (3)] = 7 dimensions
type StateVector = [f64; 6];  // Error state (3 attitude error + 3 bias)
type CovarianceMatrix = [[f64; 6]; 6];
type MeasurementVector3 = [f64; 3];  // For sun sensor, magnetometer
type MeasurementVector4 = [f64; 4];  // For star tracker (quaternion)

struct EKFState {
    // Nominal state
    attitude_quat: Quaternion<f64>,  // [q0, q1, q2, q3]
    gyro_bias: Vector3<f64>,         // [bx, by, bz]

    // Error state covariance (6x6)
    P: CovarianceMatrix,

    // Process noise
    Q: CovarianceMatrix,

    // Measurement noise (configured per sensor)
    R_star_tracker: [[f64; 3]; 3],   // 3x3 for attitude error
    R_sun_sensor: [[f64; 3]; 3],     // 3x3 for vector measurement
}
```

#### 1.2 Core Functions to Implement

##### Function: `ekf_initialize`
```rust
fn ekf_initialize(
    initial_quaternion: Quaternion<f64>,
    initial_bias: Vector3<f64>,
    initial_covariance: CovarianceMatrix,
    process_noise: CovarianceMatrix,
    measurement_noise_star: [[f64; 3]; 3],
    measurement_noise_sun: [[f64; 3]; 3],
) -> EKFState
```
**Pseudocode:**
```
1. Set attitude_quat = normalize(initial_quaternion)
2. Set gyro_bias = initial_bias
3. Set P = initial_covariance
4. Set Q = process_noise
5. Set R matrices for each sensor
6. Return initialized EKFState
```

##### Function: `ekf_predict`
```rust
fn ekf_predict(
    state: &mut EKFState,
    gyro_measurement: Vector3<f64>,
    dt: f64,
) -> ()
```
**Pseudocode:**
```
1. Correct gyro measurement: omega = gyro_measurement - gyro_bias
2. Propagate quaternion:
   - Build Omega matrix (4x4):
     Omega = | 0      -omega' |
             | omega  -[omega]×|
   - Compute quaternion derivative: q_dot = 0.5 * Omega * q
   - Update: q_new = q + q_dot * dt
   - Normalize: q_new = q_new / ||q_new||
3. Compute state transition matrix F (6x6):
   F = | I3x3 - [omega]× * dt,  -I3x3 * dt |
       | 03x3,                   I3x3       |
   where [omega]× is skew-symmetric matrix
4. Propagate covariance:
   P = F * P * F' + Q
   Note: Q should already incorporate dt scaling
5. Update state with propagated values
```

##### Function: `ekf_update_star_tracker`
```rust
fn ekf_update_star_tracker(
    state: &mut EKFState,
    measured_quaternion: Quaternion<f64>,
) -> ()
```
**Pseudocode:**
```
1. Compute error quaternion:
   q_error = q_measured ⊗ q_nominal^(-1)
   where q^(-1) = [q0, -q1, -q2, -q3] for unit quaternions
2. Extract error angles (small angle approximation):
   delta_theta = 2 * [q_error.1, q_error.2, q_error.3]
   Note: Valid when q_error.0 ≈ 1 (small rotations)
3. Form measurement matrix H (3x6):
   H = [I3x3, 03x3]  // Measures attitude error directly, not bias
4. Compute innovation:
   innovation = delta_theta  // 3x1 vector
5. Compute innovation covariance:
   S = H * P * H' + R_star_tracker  // 3x3 matrix
6. Compute Kalman gain:
   K = P * H' * inv(S)  // 6x3 matrix
7. Update error state:
   delta_x = K * innovation  // 6x1 vector
8. Update covariance (Joseph form for stability):
   I_KH = I6x6 - K * H  // 6x6 matrix
   P = I_KH * P * I_KH' + K * R_star_tracker * K'
9. Apply error state to nominal state:
   - Extract delta_theta = delta_x[0:3]
   - Convert to error quaternion:
     q_error = [1, 0.5*delta_theta[0], 0.5*delta_theta[1], 0.5*delta_theta[2]]
     Normalize if needed
   - q_new = q_nominal ⊗ q_error
   - Normalize q_new
   - Update bias: bias_new = bias + delta_x[3:6]
10. Reset error state to zero (implicit in MEKF)
```

##### Function: `ekf_update_sun_sensor`
```rust
fn ekf_update_sun_sensor(
    state: &mut EKFState,
    sun_measurement_body: Vector3<f64>,  // Unit vector in body frame
    sun_reference_inertial: Vector3<f64>, // Unit vector in inertial frame
) -> ()
```
**Pseudocode:**
```
1. Predict measurement using current attitude:
   sun_predicted_body = DCM(q_nominal) * sun_reference_inertial
   where DCM converts from inertial to body frame
2. Compute residual:
   residual = sun_measurement_body - sun_predicted_body  // 3x1 vector
3. Compute measurement Jacobian H (3x6):
   H = [-[sun_predicted_body]×, 03x3]
   Note: Negative sign because error rotation δθ creates -δθ × sun_predicted
   // Cross product matrix creates sensitivity to small rotations
4. Compute innovation covariance:
   S = H * P * H' + R_sun_sensor  // 3x3 matrix
5. Compute Kalman gain:
   K = P * H' * inv(S)  // 6x3 matrix
6. Update error state:
   delta_x = K * residual  // 6x1 vector
7. Update covariance (Joseph form):
   I_KH = I6x6 - K * H  // 6x6 matrix
   P = I_KH * P * I_KH' + K * R_sun_sensor * K'
8. Apply corrections to nominal state:
   - Extract delta_theta = delta_x[0:3]
   - Convert to error quaternion (small angle):
     q_error = [1, 0.5*delta_theta[0], 0.5*delta_theta[1], 0.5*delta_theta[2]]
     Normalize if ||delta_theta|| is large
   - q_new = q_nominal ⊗ q_error
   - Normalize q_new
   - Update bias: bias_new = bias + delta_x[3:6]
9. Reset error state to zero (implicit in MEKF)
```

##### Function: `matrix_inverse_3x3`
```rust
fn matrix_inverse_3x3(
    A: [[f64; 3]; 3],
) -> Result<[[f64; 3]; 3], &'static str>
```
**Pseudocode:**
```
1. Compute determinant:
   det = a11*(a22*a33 - a23*a32) - a12*(a21*a33 - a23*a31) + a13*(a21*a32 - a22*a31)
2. Check singularity:
   if |det| < EPSILON: return Err("Singular matrix")
3. Compute adjugate matrix:
   adj[0][0] = (a22*a33 - a23*a32)
   adj[0][1] = -(a12*a33 - a13*a32)
   ... (all 9 elements)
4. Return adj / det
```

##### Function: `enforce_positive_definite`
```rust
fn enforce_positive_definite(
    P: &mut CovarianceMatrix,
) -> ()
```
**Pseudocode:**
```
1. Make symmetric: P = 0.5 * (P + P')
2. Perform eigenvalue decomposition: P = V * D * V'
3. For each eigenvalue in D:
   if eigenvalue < MIN_EIGENVALUE:
      eigenvalue = MIN_EIGENVALUE
4. Reconstruct: P = V * D * V'
```

##### Function: `skew_symmetric_3x3`
```rust
fn skew_symmetric_3x3(v: Vector3<f64>) -> [[f64; 3]; 3]
```
**Pseudocode:**
```
Return matrix:
| 0    -v[2]  v[1] |
| v[2]  0    -v[0] |
|-v[1]  v[0]  0    |
```

#### 1.3 Integration Flow
```rust
// Main EKF loop pseudocode
fn run_ekf_cycle(state: &mut EKFState, sensors: &SensorData, dt: f64) {
    // 1. Prediction step (every cycle)
    ekf_predict(state, sensors.gyro, dt);

    // 2. Update step (when measurements available)
    if sensors.star_tracker_valid {
        ekf_update_star_tracker(state, sensors.star_tracker_quat);
    }

    if sensors.sun_sensor_valid {
        ekf_update_sun_sensor(
            state,
            sensors.sun_vector_body,
            compute_sun_reference(sensors.time)
        );
    }

    // 3. Maintain covariance health
    enforce_positive_definite(&mut state.P);
}
```

#### 1.4 Key Design Decisions for Phase 1
- Use **Multiplicative EKF (MEKF)** for quaternions to avoid singularities
- Error state representation: 3D attitude error + 3D gyro bias = 6D state
- Joseph form covariance update for numerical stability
- Separate measurement models for star tracker (quaternion) and sun sensor (vector)
- Reset error state to zero after each update (MEKF approach)
- Simple Euler integration for prediction (upgrade to RK4 in later phase)

#### 1.5 Test Plan for Phase 1

##### Unit Tests

###### Test: `test_matrix_inverse_3x3`
```rust
#[test]
fn test_matrix_inverse_3x3() {
    // Test cases:
    // 1. Identity matrix → should return identity
    // 2. Known invertible matrix → verify A * A^-1 = I
    // 3. Singular matrix → should return error
    // 4. Near-singular matrix → should return error
    // 5. Symmetric positive definite → should succeed
}
```

###### Test: `test_skew_symmetric_3x3`
```rust
#[test]
fn test_skew_symmetric_3x3() {
    // Verify properties:
    // 1. S' = -S (antisymmetric)
    // 2. S * v = v × original_vector
    // 3. Trace(S) = 0
    // 4. Eigenvalues are purely imaginary
}
```

###### Test: `test_enforce_positive_definite`
```rust
#[test]
fn test_enforce_positive_definite() {
    // Test cases:
    // 1. Already positive definite → minimal change
    // 2. Non-symmetric → should become symmetric
    // 3. Negative eigenvalues → should be corrected to MIN_EIGENVALUE
    // 4. Zero matrix → all eigenvalues set to MIN_EIGENVALUE
}
```

###### Test: `test_ekf_initialize`
```rust
#[test]
fn test_ekf_initialize() {
    // Verify:
    // 1. Quaternion is normalized
    // 2. Covariance matrix is positive definite
    // 3. All matrices have correct dimensions
    // 4. Process/measurement noise matrices are stored correctly
}
```

###### Test: `test_quaternion_operations`
```rust
#[test]
fn test_quaternion_operations() {
    // Test:
    // 1. Quaternion multiplication (q1 ⊗ q2)
    // 2. Quaternion inverse
    // 3. Quaternion to DCM conversion
    // 4. Small angle to quaternion conversion
    // 5. Quaternion normalization
}
```

##### Integration Tests

###### Test: `test_ekf_predict_stationary`
```rust
#[test]
fn test_ekf_predict_stationary() {
    // Scenario: No rotation (omega = 0)
    // Verify:
    // 1. Quaternion remains unchanged
    // 2. Bias estimate unchanged
    // 3. Covariance grows according to Q
    // 4. State transition matrix is correct
}
```

###### Test: `test_ekf_predict_constant_rate`
```rust
#[test]
fn test_ekf_predict_constant_rate() {
    // Scenario: Constant angular velocity
    // Verify:
    // 1. Quaternion propagates correctly
    // 2. After full rotation, quaternion returns to original (within numerical tolerance)
    // 3. Covariance propagation follows F*P*F' + Q
    // 4. Quaternion remains normalized
}
```

###### Test: `test_ekf_predict_with_bias`
```rust
#[test]
fn test_ekf_predict_with_bias() {
    // Scenario: Gyro measurements with known bias
    // Verify:
    // 1. Corrected angular velocity = measurement - bias
    // 2. Quaternion propagates with corrected rate
    // 3. Bias remains constant in prediction
}
```

###### Test: `test_ekf_update_star_tracker_perfect_measurement`
```rust
#[test]
fn test_ekf_update_star_tracker_perfect_measurement() {
    // Scenario: Star tracker measurement matches prediction
    // Verify:
    // 1. Innovation is near zero
    // 2. State barely changes
    // 3. Covariance decreases (information gain)
    // 4. Joseph form maintains positive definiteness
}
```

###### Test: `test_ekf_update_star_tracker_with_error`
```rust
#[test]
fn test_ekf_update_star_tracker_with_error() {
    // Scenario: Known attitude error in measurement
    // Setup: Initialize with wrong attitude, provide correct measurement
    // Verify:
    // 1. Innovation reflects the error
    // 2. Kalman gain is computed correctly
    // 3. State moves toward measurement (weighted by gain)
    // 4. Bias estimate is updated
    // 5. Final quaternion is normalized
}
```

###### Test: `test_ekf_update_sun_sensor_perfect_measurement`
```rust
#[test]
fn test_ekf_update_sun_sensor_perfect_measurement() {
    // Scenario: Sun vector measurement matches prediction
    // Verify:
    // 1. Residual near zero
    // 2. Minimal state update
    // 3. Covariance decreases
}
```

###### Test: `test_ekf_update_sun_sensor_perpendicular_error`
```rust
#[test]
fn test_ekf_update_sun_sensor_perpendicular_error() {
    // Scenario: Error perpendicular to sun vector
    // This tests observability - sun sensor can't observe rotation around sun vector
    // Verify:
    // 1. Updates only observable components
    // 2. Unobservable direction maintains uncertainty
}
```

###### Test: `test_measurement_jacobian_sun_sensor`
```rust
#[test]
fn test_measurement_jacobian_sun_sensor() {
    // Verify Jacobian computation:
    // 1. Numerical differentiation matches analytical Jacobian
    // 2. H = -[sun_predicted]× has correct structure
    // 3. Rank of H reflects observability
}
```

##### End-to-End Tests

###### Test: `test_ekf_full_cycle_convergence`
```rust
#[test]
fn test_ekf_full_cycle_convergence() {
    // Scenario: Start with initial error, run predict/update cycles
    // Measurements: Alternating star tracker and sun sensor
    // Verify:
    // 1. Error decreases over time
    // 2. Covariance reaches steady state
    // 3. Innovation stays within expected bounds (chi-squared test)
    // 4. Bias estimate converges to true bias
}
```

###### Test: `test_ekf_sensor_dropout`
```rust
#[test]
fn test_ekf_sensor_dropout() {
    // Scenario: Periods without measurements (only prediction)
    // Verify:
    // 1. Covariance grows during prediction-only periods
    // 2. State propagates correctly without measurements
    // 3. Recovery when measurements resume
}
```

###### Test: `test_ekf_large_initial_error`
```rust
#[test]
fn test_ekf_large_initial_error() {
    // Scenario: 90+ degree initial attitude error
    // Note: Tests limits of small angle approximation
    // Verify:
    // 1. Filter remains stable
    // 2. Convergence (may be slower)
    // 3. No quaternion denormalization
}
```

###### Test: `test_ekf_gyro_bias_estimation`
```rust
#[test]
fn test_ekf_gyro_bias_estimation() {
    // Scenario: Unknown but constant gyro bias
    // Verify:
    // 1. Bias estimate converges to true value
    // 2. Attitude accuracy improves as bias is learned
    // 3. Convergence rate matches theoretical expectations
}
```

##### Performance Tests

###### Test: `test_ekf_numerical_stability_extended_run`
```rust
#[test]
fn test_ekf_numerical_stability_extended_run() {
    // Run for 10,000+ iterations
    // Monitor:
    // 1. Covariance remains positive definite
    // 2. Quaternion normalization drift
    // 3. No NaN or infinity values
    // 4. Eigenvalue bounds maintained
}
```

###### Test: `test_ekf_monte_carlo_accuracy`
```rust
#[test]
fn test_ekf_monte_carlo_accuracy() {
    // Run 100+ simulations with random:
    // - Initial conditions
    // - Measurement noise realizations
    // - Process noise realizations
    // Verify:
    // 1. RMS error matches theoretical predictions
    // 2. Innovation statistics are consistent (NEES test)
    // 3. 3-sigma bounds contain ~99.7% of errors
}
```

##### Test Data Generation

```rust
// Helper functions for test data
fn generate_random_quaternion() -> Quaternion<f64> { /* ... */ }
fn generate_random_rotation_rate() -> Vector3<f64> { /* ... */ }
fn generate_covariance_matrix(scale: f64) -> [[f64; 6]; 6] { /* ... */ }
fn add_measurement_noise(measurement: Vector3<f64>, R: [[f64; 3]; 3]) -> Vector3<f64> { /* ... */ }

// Truth model for comparison
struct TruthModel {
    true_quaternion: Quaternion<f64>,
    true_bias: Vector3<f64>,
    true_omega: Vector3<f64>,
}

impl TruthModel {
    fn propagate(&mut self, dt: f64) { /* ... */ }
    fn get_star_tracker_measurement(&self, noise: [[f64; 3]; 3]) -> Quaternion<f64> { /* ... */ }
    fn get_sun_sensor_measurement(&self, sun_inertial: Vector3<f64>, noise: [[f64; 3]; 3]) -> Vector3<f64> { /* ... */ }
}
```

##### Test Configuration

```rust
// Test parameters
const TEST_DT: f64 = 0.01;  // 100 Hz
const TEST_DURATION: f64 = 100.0;  // seconds
const GYRO_NOISE_SIGMA: f64 = 0.001;  // rad/s
const GYRO_BIAS_SIGMA: f64 = 0.0001;  // rad/s
const STAR_TRACKER_SIGMA: f64 = 0.0001;  // rad (per axis)
const SUN_SENSOR_SIGMA: f64 = 0.01;  // rad
const INITIAL_ATTITUDE_ERROR: f64 = 0.1;  // rad
const INITIAL_BIAS_ERROR: f64 = 0.01;  // rad/s
```

##### Success Criteria

1. **Unit tests**: 100% pass rate
2. **Integration tests**: All scenarios handle correctly
3. **Convergence**: Attitude error < 0.001 rad within 50 seconds
4. **Bias estimation**: Bias error < 0.0001 rad/s within 100 seconds
5. **Numerical stability**: No failures in 10,000 iteration test
6. **Statistical consistency**: NEES test passes at 95% confidence level
7. **Performance**: Single update cycle < 1ms on target hardware

### Phase 2: Attitude-Specific Implementation
- [ ] **Quaternion-based EKF (MEKF)**
  - Implement multiplicative EKF for quaternions
  - Error quaternion representation
  - Quaternion normalization after updates
  - Reset operation for error states

- [ ] **MRP-based EKF**
  - Direct EKF implementation for MRP
  - Shadow MRP switching logic
  - Singularity avoidance

- [ ] **Process models**
  - Gyroscope model with bias estimation
  - Process noise tuning parameters
  - Time-varying noise models

### Phase 3: Sensor Models
- [ ] **Magnetometer measurement model**
  - Magnetic field reference vector
  - Measurement Jacobian computation
  - Magnetic declination handling

- [ ] **Sun sensor measurement model**
  - Sun vector reference computation (ephemeris)
  - Measurement Jacobian
  - Eclipse detection

- [ ] **Star tracker measurement model**
  - Attitude quaternion direct measurement
  - Measurement noise characterization
  - Availability/validity checks

- [ ] **IMU integration**
  - Accelerometer measurements for gravity reference
  - Gyroscope bias estimation
  - Allan variance noise characterization

### Phase 4: Advanced Features
- [ ] **Adaptive filtering**
  - Innovation-based adaptive tuning
  - Multiple model adaptive estimation (MMAE)
  - Fading memory filter option

- [ ] **Observability analysis**
  - Observability Gramian computation
  - Sensor configuration analysis
  - Minimum sensor requirements detection

- [ ] **Filter health monitoring**
  - Innovation consistency checks (NEES/NIS tests)
  - Covariance matrix positive-definiteness enforcement
  - Divergence detection and recovery

### Phase 5: Testing and Validation
- [ ] **Unit tests**
  - Matrix operation tests
  - Individual EKF step tests
  - Sensor model validation

- [ ] **Integration tests**
  - Full filter cycle tests
  - Multi-sensor fusion scenarios
  - Edge cases (singularities, sensor failures)

- [ ] **Simulation examples**
  - Tumbling satellite with bias estimation
  - Three-axis stabilized spacecraft
  - Comparison with TRIAD/QUEST algorithms
  - Monte Carlo performance analysis

## High Priority (Security/Reliability)
- [ ] Add numerical stability checks for matrix operations
- [ ] Implement proper error handling for singular matrices
- [ ] Add bounds checking for all array/matrix operations
- [ ] Validate sensor measurement ranges and units

## Medium Priority (Performance/Scale)
- [ ] Optimize matrix operations for sparse matrices
- [ ] Implement efficient in-place operations
- [ ] Add SIMD optimizations for matrix math
- [ ] Consider GPU acceleration for batch processing

## Low Priority (Nice to Have)
- [ ] Add comprehensive logging with filter statistics
- [ ] Visualization tools for covariance ellipsoids
- [ ] Real-time performance profiling
- [ ] Configuration file support for filter parameters
- [ ] Add smoothing capability (forward-backward pass)

## Documentation Tasks
- [ ] Write architecture document for EKF module design
- [ ] Create implementation guide with equations
- [ ] Add examples for each sensor type
- [ ] Document tuning guidelines for process/measurement noise

## Dependencies to Evaluate
- [ ] Evaluate nalgebra vs ndarray for matrix operations
  - **nalgebra** pros: Designed for computer graphics/robotics, has built-in quaternion support, eigenvalue decomposition
  - **ndarray** pros: More general purpose, better for large matrices
  - **Recommendation for Phase 1**: Use nalgebra for its geometric focus and built-in decompositions
- [ ] Consider adding statistical testing crate for NEES/NIS tests
- [ ] Evaluate optimization crates for parameter tuning

## External Libraries Decision for Phase 1
For the initial implementation, we'll use what's already in the codebase:
1. **vecmath** (existing) - For 3x3 matrix operations
2. **quaternion** (existing) - For quaternion operations
3. **Custom implementations** - For 6x6 matrices:
   - Build on existing `Vector6` type in `src/math.rs`
   - Implement custom `Matrix6` type as `[[f64; 6]; 6]`
   - Write our own 6x6 matrix operations (multiplication, addition, transpose)
   - Implement simplified matrix inversion for symmetric positive definite matrices
   - For eigenvalue decomposition: Start with simple power iteration or use nalgebra only if needed

**Prototyping shortcut**: If eigenvalue decomposition proves too complex, we can:
- Skip the `enforce_positive_definite` function initially
- Or add nalgebra later specifically for `symmetric_eigen()` if needed
- Document this as technical debt in TODO.md

## Known Shortcuts (Prototyping)
- [ ] Currently using simple Euler integration for propagation (should upgrade to RK4)
- [ ] No consideration for computational efficiency yet
- [ ] Hardcoded maximum matrix sizes
- [ ] No parallelization of independent operations
- [ ] Missing comprehensive input validation