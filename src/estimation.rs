//! Estimation module - Extended Kalman Filter implementation

use crate::kinematics;
use crate::math::{
    enforce_positive_definite_simple, matrix3_try_inverse, matrix6_add, matrix6_identity,
    matrix6_mul, matrix6_transpose, matrix6_zero, quat_normalize, vec3_tilde,
    Matrix6, Vector6,
};
use quaternion::Quaternion;
use vecmath::{vec3_add, vec3_sub, Matrix3, Vector3};

/// EKF state containing nominal state and error covariance
pub struct EKFState {
    /// Nominal attitude quaternion [q0, q1, q2, q3]
    pub attitude_quat: Quaternion<f64>,
    /// Gyroscope bias estimate [bx, by, bz]
    pub gyro_bias: Vector3<f64>,
    /// Error state covariance matrix (6x6)
    pub p: Matrix6,
    /// Process noise covariance matrix (6x6)
    pub q: Matrix6,
    /// Star tracker measurement noise (3x3)
    pub r_star_tracker: Matrix3<f64>,
    /// Sun sensor measurement noise (3x3)
    pub r_sun_sensor: Matrix3<f64>,
}

/// Initialize EKF state
pub fn ekf_initialize(
    initial_quaternion: Quaternion<f64>,
    initial_bias: Vector3<f64>,
    initial_covariance: Matrix6,
    process_noise: Matrix6,
    measurement_noise_star: Matrix3<f64>,
    measurement_noise_sun: Matrix3<f64>,
) -> EKFState {
    EKFState {
        attitude_quat: quat_normalize(initial_quaternion),
        gyro_bias: initial_bias,
        p: initial_covariance,
        q: process_noise,
        r_star_tracker: measurement_noise_star,
        r_sun_sensor: measurement_noise_sun,
    }
}

/// EKF prediction step
pub fn ekf_predict(state: &mut EKFState, gyro_measurement: Vector3<f64>, dt: f64) {
    // 1. Correct gyro measurement
    let omega = vec3_sub(gyro_measurement, state.gyro_bias);

    // 2. Propagate quaternion using Omega matrix
    let omega_matrix = [
        [0.0, -omega[0], -omega[1], -omega[2]],
        [omega[0], 0.0, omega[2], -omega[1]],
        [omega[1], -omega[2], 0.0, omega[0]],
        [omega[2], omega[1], -omega[0], 0.0],
    ];

    let q = state.attitude_quat;
    let q_vec = [q.0, q.1[0], q.1[1], q.1[2]];
    let mut q_dot = [0.0; 4];

    for i in 0..4 {
        for j in 0..4 {
            q_dot[i] += 0.5 * omega_matrix[i][j] * q_vec[j];
        }
    }

    let q_new = (
        q.0 + q_dot[0] * dt,
        [
            q.1[0] + q_dot[1] * dt,
            q.1[1] + q_dot[2] * dt,
            q.1[2] + q_dot[3] * dt,
        ],
    );
    state.attitude_quat = quat_normalize(q_new);

    // 3. Compute state transition matrix F (6x6)
    let omega_tilde = vec3_tilde(omega);
    let mut f = matrix6_identity();

    // F[0:3, 0:3] = I - [omega]× * dt
    for i in 0..3 {
        for j in 0..3 {
            f[i][j] = if i == j { 1.0 } else { 0.0 } - omega_tilde[i][j] * dt;
        }
    }

    // F[0:3, 3:6] = -I * dt
    for i in 0..3 {
        f[i][i + 3] = -dt;
    }

    // F[3:6, 0:3] = 0 (already zero)
    // F[3:6, 3:6] = I (already identity)

    // 4. Propagate covariance: P = F * P * F' + Q
    let f_transpose = matrix6_transpose(&f);
    let temp = matrix6_mul(&f, &state.p);
    let fpf_t = matrix6_mul(&temp, &f_transpose);
    state.p = matrix6_add(&fpf_t, &state.q);
}

/// EKF update step for star tracker measurements
pub fn ekf_update_star_tracker(state: &mut EKFState, measured_quaternion: Quaternion<f64>) {
    // 1. Compute error quaternion
    let q_measured = quat_normalize(measured_quaternion);
    let q_nominal_inv = (state.attitude_quat.0, [-state.attitude_quat.1[0], -state.attitude_quat.1[1], -state.attitude_quat.1[2]]);
    let q_error = quaternion::mul(q_measured, q_nominal_inv);

    // 2. Extract error angles (small angle approximation)
    let delta_theta = [
        2.0 * q_error.1[0],
        2.0 * q_error.1[1],
        2.0 * q_error.1[2],
    ];

    // 3. Form measurement matrix H (3x6)
    let mut h = matrix6_zero();
    for i in 0..3 {
        h[i][i] = 1.0; // I3x3 for attitude error
        // 0 for bias (columns 3-5)
    }

    // 4. Compute innovation covariance S = H * P * H' + R
    let h_3x6 = [
        [h[0][0], h[0][1], h[0][2], h[0][3], h[0][4], h[0][5]],
        [h[1][0], h[1][1], h[1][2], h[1][3], h[1][4], h[1][5]],
        [h[2][0], h[2][1], h[2][2], h[2][3], h[2][4], h[2][5]],
    ];

    let hp = matrix3x6_matrix6_mul(&h_3x6, &state.p);
    let ht = matrix3x6_transpose(&h_3x6);
    let hpht = matrix3x6_matrix6x3_mul(&hp, &ht);
    let s = matrix3_add(&hpht, &state.r_star_tracker);

    // 5. Compute Kalman gain K = P * H' * S^(-1)
    let s_inv = matrix3_try_inverse(&s).expect("Innovation covariance is singular");
    let ph_t = matrix6_matrix6x3_mul(&state.p, &ht);
    let k = matrix6x3_matrix3_mul(&ph_t, &s_inv);

    // 6. Update error state
    let innovation = delta_theta;
    let delta_x = matrix6x3_vec3_mul(&k, &innovation);

    // 7. Update covariance (Joseph form)
    // For Joseph form: P = (I - K*H)*P*(I - K*H)' + K*R*K'
    let kh = matrix6x3_matrix3x6_mul(&k, &h_3x6);
    let i_kh = matrix6_sub(&matrix6_identity(), &kh);
    let i_kh_t = matrix6_transpose(&i_kh);
    let temp1 = matrix6_mul(&i_kh, &state.p);
    let temp2 = matrix6_mul(&temp1, &i_kh_t);

    // K*R*K' term - k is 6x3, R is 3x3, so K*R is 6x3, K*R*K' is 6x6
    let kr = matrix6x3_matrix3_mul(&k, &state.r_star_tracker);
    let k_transpose = matrix6x3_transpose(&k);
    let krk_t = matrix6_mul_6x3_3x6(&kr, &k_transpose);
    state.p = matrix6_add(&temp2, &krk_t);

    // 8. Apply corrections to nominal state
    let delta_theta_correction = [delta_x[0], delta_x[1], delta_x[2]];
    let q_error_correction = (
        1.0,
        [
            0.5 * delta_theta_correction[0],
            0.5 * delta_theta_correction[1],
            0.5 * delta_theta_correction[2],
        ],
    );
    let q_error_norm = quat_normalize(q_error_correction);
    state.attitude_quat = quat_normalize(quaternion::mul(state.attitude_quat, q_error_norm));

    // Update bias
    state.gyro_bias = vec3_add(state.gyro_bias, [delta_x[3], delta_x[4], delta_x[5]]);

    // 9. Maintain covariance health
    enforce_positive_definite_simple(&mut state.p);
}

/// EKF update step for sun sensor measurements
pub fn ekf_update_sun_sensor(
    state: &mut EKFState,
    sun_measurement_body: Vector3<f64>,
    sun_reference_inertial: Vector3<f64>,
) {
    // 1. Predict measurement using current attitude
    let dcm = kinematics::quat_to_dcm(&state.attitude_quat);
    let sun_predicted_body = vecmath::row_mat3_transform(dcm, sun_reference_inertial);

    // 2. Compute residual
    let residual = vec3_sub(sun_measurement_body, sun_predicted_body);

    // 3. Compute measurement Jacobian H (3x6)
    let sun_tilde = vec3_tilde(sun_predicted_body);
    let mut h = matrix6_zero();
    for i in 0..3 {
        for j in 0..3 {
            h[i][j] = -sun_tilde[i][j]; // -[sun_predicted]×
        }
        // Columns 3-5 remain zero (no direct bias observation)
    }

    // 4. Compute innovation covariance S = H * P * H' + R
    let h_3x6 = [
        [h[0][0], h[0][1], h[0][2], h[0][3], h[0][4], h[0][5]],
        [h[1][0], h[1][1], h[1][2], h[1][3], h[1][4], h[1][5]],
        [h[2][0], h[2][1], h[2][2], h[2][3], h[2][4], h[2][5]],
    ];

    let hp = matrix3x6_matrix6_mul(&h_3x6, &state.p);
    let ht = matrix3x6_transpose(&h_3x6);
    let hpht = matrix3x6_matrix6x3_mul(&hp, &ht);
    let s = matrix3_add(&hpht, &state.r_sun_sensor);

    // 5. Compute Kalman gain K = P * H' * S^(-1)
    let s_inv = matrix3_try_inverse(&s).expect("Innovation covariance is singular");
    let ph_t = matrix6_matrix6x3_mul(&state.p, &ht);
    let k = matrix6x3_matrix3_mul(&ph_t, &s_inv);

    // 6. Update error state
    let delta_x = matrix6x3_vec3_mul(&k, &residual);

    // 7. Update covariance (Joseph form)
    let kh = matrix6x3_matrix3x6_mul(&k, &h_3x6);
    let i_kh = matrix6_sub(&matrix6_identity(), &kh);
    let i_kh_t = matrix6_transpose(&i_kh);
    let temp1 = matrix6_mul(&i_kh, &state.p);
    let temp2 = matrix6_mul(&temp1, &i_kh_t);

    // K*R*K' term
    let kr = matrix6x3_matrix3_mul(&k, &state.r_sun_sensor);
    let k_transpose = matrix6x3_transpose(&k);
    let krk_t = matrix6_mul_6x3_3x6(&kr, &k_transpose);
    state.p = matrix6_add(&temp2, &krk_t);

    // 8. Apply corrections to nominal state
    let delta_theta_correction = [delta_x[0], delta_x[1], delta_x[2]];
    let q_error_correction = (
        1.0,
        [
            0.5 * delta_theta_correction[0],
            0.5 * delta_theta_correction[1],
            0.5 * delta_theta_correction[2],
        ],
    );
    let q_error_norm = quat_normalize(q_error_correction);
    state.attitude_quat = quat_normalize(quaternion::mul(state.attitude_quat, q_error_norm));

    // Update bias
    state.gyro_bias = vec3_add(state.gyro_bias, [delta_x[3], delta_x[4], delta_x[5]]);

    // 9. Maintain covariance health
    enforce_positive_definite_simple(&mut state.p);
}

// Helper functions for mixed matrix operations

/// Multiply 3x6 matrix by 6x6 matrix -> 3x6 matrix
fn matrix3x6_matrix6_mul(a: &[[f64; 6]; 3], b: &Matrix6) -> [[f64; 6]; 3] {
    let mut result = [[0.0; 6]; 3];
    for i in 0..3 {
        for j in 0..6 {
            for k in 0..6 {
                result[i][j] += a[i][k] * b[k][j];
            }
        }
    }
    result
}

/// Transpose 3x6 matrix -> 6x3 matrix
fn matrix3x6_transpose(a: &[[f64; 6]; 3]) -> [[f64; 3]; 6] {
    let mut result = [[0.0; 3]; 6];
    for i in 0..3 {
        for j in 0..6 {
            result[j][i] = a[i][j];
        }
    }
    result
}

/// Multiply 3x6 matrix by 6x3 matrix -> 3x3 matrix
fn matrix3x6_matrix6x3_mul(a: &[[f64; 6]; 3], b: &[[f64; 3]; 6]) -> Matrix3<f64> {
    let mut result = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            for k in 0..6 {
                result[i][j] += a[i][k] * b[k][j];
            }
        }
    }
    result
}

/// Add two 3x3 matrices
fn matrix3_add(a: &Matrix3<f64>, b: &Matrix3<f64>) -> Matrix3<f64> {
    [
        [a[0][0] + b[0][0], a[0][1] + b[0][1], a[0][2] + b[0][2]],
        [a[1][0] + b[1][0], a[1][1] + b[1][1], a[1][2] + b[1][2]],
        [a[2][0] + b[2][0], a[2][1] + b[2][1], a[2][2] + b[2][2]],
    ]
}

/// Multiply 6x6 matrix by 6x3 matrix -> 6x3 matrix
fn matrix6_matrix6x3_mul(a: &Matrix6, b: &[[f64; 3]; 6]) -> [[f64; 3]; 6] {
    let mut result = [[0.0; 3]; 6];
    for i in 0..6 {
        for j in 0..3 {
            for k in 0..6 {
                result[i][j] += a[i][k] * b[k][j];
            }
        }
    }
    result
}

/// Multiply 6x3 matrix by 3x3 matrix -> 6x3 matrix
fn matrix6x3_matrix3_mul(a: &[[f64; 3]; 6], b: &Matrix3<f64>) -> [[f64; 3]; 6] {
    let mut result = [[0.0; 3]; 6];
    for i in 0..6 {
        for j in 0..3 {
            for k in 0..3 {
                result[i][j] += a[i][k] * b[k][j];
            }
        }
    }
    result
}

/// Multiply 6x3 matrix by 3D vector -> 6D vector
fn matrix6x3_vec3_mul(a: &[[f64; 3]; 6], v: &Vector3<f64>) -> Vector6 {
    let mut result = [0.0; 6];
    for i in 0..6 {
        for j in 0..3 {
            result[i] += a[i][j] * v[j];
        }
    }
    result
}

/// Multiply 6x3 matrix by 3x6 matrix -> 6x6 matrix (for K*H computation)
fn matrix6x3_matrix3x6_mul(a: &[[f64; 3]; 6], b: &[[f64; 6]; 3]) -> Matrix6 {
    let mut result = matrix6_zero();
    for i in 0..6 {
        for j in 0..6 {
            for k in 0..3 {
                result[i][j] += a[i][k] * b[k][j];
            }
        }
    }
    result
}

/// Subtract two 6x6 matrices
fn matrix6_sub(a: &Matrix6, b: &Matrix6) -> Matrix6 {
    let mut result = matrix6_zero();
    for i in 0..6 {
        for j in 0..6 {
            result[i][j] = a[i][j] - b[i][j];
        }
    }
    result
}

/// Transpose 6x3 matrix -> 3x6 matrix
fn matrix6x3_transpose(a: &[[f64; 3]; 6]) -> [[f64; 6]; 3] {
    let mut result = [[0.0; 6]; 3];
    for i in 0..6 {
        for j in 0..3 {
            result[j][i] = a[i][j];
        }
    }
    result
}

/// Multiply 6x3 matrix by 3x6 matrix -> 6x6 matrix
fn matrix6_mul_6x3_3x6(a: &[[f64; 3]; 6], b: &[[f64; 6]; 3]) -> Matrix6 {
    let mut result = matrix6_zero();
    for i in 0..6 {
        for j in 0..6 {
            for k in 0..3 {
                result[i][j] += a[i][k] * b[k][j];
            }
        }
    }
    result
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::math::{matrix6_identity, matrix6_scale};

    // Test parameters from TODO.md
    const TEST_DT: f64 = 0.01;
    const GYRO_NOISE_SIGMA: f64 = 0.001;
    const GYRO_BIAS_SIGMA: f64 = 0.0001;
    const STAR_TRACKER_SIGMA: f64 = 0.0001;
    const SUN_SENSOR_SIGMA: f64 = 0.01;
    const INITIAL_ATTITUDE_ERROR: f64 = 0.1;
    const INITIAL_BIAS_ERROR: f64 = 0.01;

    #[test]
    fn test_ekf_initialize() {
        let initial_quat = (1.0, [0.0, 0.0, 0.0]);
        let initial_bias = [0.01, -0.005, 0.002];
        let initial_cov = matrix6_scale(&matrix6_identity(), 0.1);
        let process_noise = matrix6_scale(&matrix6_identity(), 0.001);
        let star_noise = [[STAR_TRACKER_SIGMA.powi(2), 0.0, 0.0],
                          [0.0, STAR_TRACKER_SIGMA.powi(2), 0.0],
                          [0.0, 0.0, STAR_TRACKER_SIGMA.powi(2)]];
        let sun_noise = [[SUN_SENSOR_SIGMA.powi(2), 0.0, 0.0],
                         [0.0, SUN_SENSOR_SIGMA.powi(2), 0.0],
                         [0.0, 0.0, SUN_SENSOR_SIGMA.powi(2)]];

        let state = ekf_initialize(
            initial_quat,
            initial_bias,
            initial_cov,
            process_noise,
            star_noise,
            sun_noise,
        );

        // Verify quaternion is normalized
        let q_len = quaternion::len(state.attitude_quat);
        assert!((q_len - 1.0).abs() < 1e-10);

        // Verify covariance matrix dimensions and positive definiteness
        for i in 0..6 {
            assert!(state.p[i][i] > 0.0); // Diagonal elements should be positive
        }

        // Verify stored values
        assert_eq!(state.gyro_bias, initial_bias);
    }

    #[test]
    fn test_ekf_predict_stationary() {
        let initial_quat = (1.0, [0.0, 0.0, 0.0]);
        let initial_bias = [0.0, 0.0, 0.0];
        let initial_cov = matrix6_scale(&matrix6_identity(), 0.01);
        let process_noise = matrix6_scale(&matrix6_identity(), 0.001);
        let star_noise = [[STAR_TRACKER_SIGMA.powi(2), 0.0, 0.0],
                          [0.0, STAR_TRACKER_SIGMA.powi(2), 0.0],
                          [0.0, 0.0, STAR_TRACKER_SIGMA.powi(2)]];
        let sun_noise = [[SUN_SENSOR_SIGMA.powi(2), 0.0, 0.0],
                         [0.0, SUN_SENSOR_SIGMA.powi(2), 0.0],
                         [0.0, 0.0, SUN_SENSOR_SIGMA.powi(2)]];

        let mut state = ekf_initialize(
            initial_quat,
            initial_bias,
            initial_cov,
            process_noise,
            star_noise,
            sun_noise,
        );

        let original_quat = state.attitude_quat;
        let original_bias = state.gyro_bias;

        // No rotation (omega = 0)
        let gyro_measurement = [0.0, 0.0, 0.0];
        ekf_predict(&mut state, gyro_measurement, TEST_DT);

        // Quaternion should remain unchanged (within numerical precision)
        let q_diff_vec = [
            state.attitude_quat.0 - original_quat.0,
            state.attitude_quat.1[0] - original_quat.1[0],
            state.attitude_quat.1[1] - original_quat.1[1],
            state.attitude_quat.1[2] - original_quat.1[2],
        ];
        let q_diff = (q_diff_vec[0]*q_diff_vec[0] + q_diff_vec[1]*q_diff_vec[1] + q_diff_vec[2]*q_diff_vec[2] + q_diff_vec[3]*q_diff_vec[3]).sqrt();
        assert!(q_diff < 1e-10);

        // Bias estimate should remain unchanged
        for i in 0..3 {
            assert!((state.gyro_bias[i] - original_bias[i]).abs() < 1e-12);
        }

        // Covariance should grow according to Q
        // Since F = I for stationary case, P_new = P + Q
        for i in 0..6 {
            assert!(state.p[i][i] > initial_cov[i][i]); // Should have grown
        }
    }

    #[test]
    fn test_ekf_predict_constant_rate() {
        let initial_quat = (1.0, [0.0, 0.0, 0.0]);
        let initial_bias = [0.0, 0.0, 0.0];
        let initial_cov = matrix6_scale(&matrix6_identity(), 0.01);
        let process_noise = matrix6_scale(&matrix6_identity(), 0.0001);
        let star_noise = [[STAR_TRACKER_SIGMA.powi(2), 0.0, 0.0],
                          [0.0, STAR_TRACKER_SIGMA.powi(2), 0.0],
                          [0.0, 0.0, STAR_TRACKER_SIGMA.powi(2)]];
        let sun_noise = [[SUN_SENSOR_SIGMA.powi(2), 0.0, 0.0],
                         [0.0, SUN_SENSOR_SIGMA.powi(2), 0.0],
                         [0.0, 0.0, SUN_SENSOR_SIGMA.powi(2)]];

        let mut state = ekf_initialize(
            initial_quat,
            initial_bias,
            initial_cov,
            process_noise,
            star_noise,
            sun_noise,
        );

        // Constant angular velocity around z-axis
        let gyro_measurement = [0.0, 0.0, 0.1]; // 0.1 rad/s

        // Propagate for one full rotation (2*pi / 0.1 = 62.83 seconds)
        let num_steps = (2.0 * std::f64::consts::PI / 0.1 / TEST_DT) as usize;

        for _ in 0..num_steps {
            ekf_predict(&mut state, gyro_measurement, TEST_DT);
        }

        // After full rotation, quaternion should return to original (within tolerance)
        let q_diff_vec = [
            state.attitude_quat.0 - initial_quat.0,
            state.attitude_quat.1[0] - initial_quat.1[0],
            state.attitude_quat.1[1] - initial_quat.1[1],
            state.attitude_quat.1[2] - initial_quat.1[2],
        ];
        let q_diff = (q_diff_vec[0]*q_diff_vec[0] + q_diff_vec[1]*q_diff_vec[1] + q_diff_vec[2]*q_diff_vec[2] + q_diff_vec[3]*q_diff_vec[3]).sqrt();
        assert!(q_diff < 0.01); // Allow some numerical drift

        // Quaternion should remain normalized
        let q_len = quaternion::len(state.attitude_quat);
        assert!((q_len - 1.0).abs() < 1e-10);
    }

    #[test]
    fn test_ekf_predict_with_bias() {
        let initial_quat = (1.0, [0.0, 0.0, 0.0]);
        let known_bias = [0.01, -0.005, 0.002];
        let initial_cov = matrix6_scale(&matrix6_identity(), 0.01);
        let process_noise = matrix6_scale(&matrix6_identity(), 0.0001);
        let star_noise = [[STAR_TRACKER_SIGMA.powi(2), 0.0, 0.0],
                          [0.0, STAR_TRACKER_SIGMA.powi(2), 0.0],
                          [0.0, 0.0, STAR_TRACKER_SIGMA.powi(2)]];
        let sun_noise = [[SUN_SENSOR_SIGMA.powi(2), 0.0, 0.0],
                         [0.0, SUN_SENSOR_SIGMA.powi(2), 0.0],
                         [0.0, 0.0, SUN_SENSOR_SIGMA.powi(2)]];

        let mut state = ekf_initialize(
            initial_quat,
            known_bias,
            initial_cov,
            process_noise,
            star_noise,
            sun_noise,
        );

        // Gyro measurements with bias
        let true_omega = [0.0, 0.0, 0.1];
        let gyro_measurement = vec3_add(true_omega, known_bias);

        ekf_predict(&mut state, gyro_measurement, TEST_DT);

        // Bias should remain constant in prediction
        for i in 0..3 {
            assert!((state.gyro_bias[i] - known_bias[i]).abs() < 1e-12);
        }

        // The quaternion should propagate with corrected rate (true_omega)
        // For small dt, quaternion change should be approximately 0.5 * true_omega * dt
        let expected_delta_q = [
            0.5 * true_omega[0] * TEST_DT,
            0.5 * true_omega[1] * TEST_DT,
            0.5 * true_omega[2] * TEST_DT,
        ];

        // Check that quaternion changed in the right direction
        assert!((state.attitude_quat.1[2] - expected_delta_q[2]).abs() < 0.001);
    }

    #[test]
    fn test_ekf_update_star_tracker_perfect_measurement() {
        let initial_quat = (1.0, [0.0, 0.0, 0.0]);
        let initial_bias = [0.0, 0.0, 0.0];
        let initial_cov = matrix6_scale(&matrix6_identity(), 0.01);
        let process_noise = matrix6_scale(&matrix6_identity(), 0.0001);
        let star_noise = [[STAR_TRACKER_SIGMA.powi(2), 0.0, 0.0],
                          [0.0, STAR_TRACKER_SIGMA.powi(2), 0.0],
                          [0.0, 0.0, STAR_TRACKER_SIGMA.powi(2)]];
        let sun_noise = [[SUN_SENSOR_SIGMA.powi(2), 0.0, 0.0],
                         [0.0, SUN_SENSOR_SIGMA.powi(2), 0.0],
                         [0.0, 0.0, SUN_SENSOR_SIGMA.powi(2)]];

        let mut state = ekf_initialize(
            initial_quat,
            initial_bias,
            initial_cov,
            process_noise,
            star_noise,
            sun_noise,
        );

        let original_cov_trace = (0..6).map(|i| state.p[i][i]).sum::<f64>();

        // Perfect measurement (same as current estimate)
        let measured_quat = state.attitude_quat;

        ekf_update_star_tracker(&mut state, measured_quat);

        // Innovation should be near zero (quaternion should barely change)
        let q_diff_vec = [
            state.attitude_quat.0 - initial_quat.0,
            state.attitude_quat.1[0] - initial_quat.1[0],
            state.attitude_quat.1[1] - initial_quat.1[1],
            state.attitude_quat.1[2] - initial_quat.1[2],
        ];
        let q_diff = (q_diff_vec[0]*q_diff_vec[0] + q_diff_vec[1]*q_diff_vec[1] + q_diff_vec[2]*q_diff_vec[2] + q_diff_vec[3]*q_diff_vec[3]).sqrt();
        assert!(q_diff < 1e-6);

        // Covariance should decrease (information gain)
        let new_cov_trace = (0..6).map(|i| state.p[i][i]).sum::<f64>();
        assert!(new_cov_trace < original_cov_trace);
    }

    #[test]
    fn test_ekf_update_star_tracker_with_error() {
        let initial_quat = (1.0, [0.0, 0.0, 0.0]);
        let initial_bias = [0.0, 0.0, 0.0];
        let initial_cov = matrix6_scale(&matrix6_identity(), 0.1);
        let process_noise = matrix6_scale(&matrix6_identity(), 0.0001);
        let star_noise = [[STAR_TRACKER_SIGMA.powi(2), 0.0, 0.0],
                          [0.0, STAR_TRACKER_SIGMA.powi(2), 0.0],
                          [0.0, 0.0, STAR_TRACKER_SIGMA.powi(2)]];
        let sun_noise = [[SUN_SENSOR_SIGMA.powi(2), 0.0, 0.0],
                         [0.0, SUN_SENSOR_SIGMA.powi(2), 0.0],
                         [0.0, 0.0, SUN_SENSOR_SIGMA.powi(2)]];

        let mut state = ekf_initialize(
            initial_quat,
            initial_bias,
            initial_cov,
            process_noise,
            star_noise,
            sun_noise,
        );

        // Introduce a known attitude error - rotate by small angle around z-axis
        let small_angle = 0.05f64; // radians
        let error_quat = (
            (small_angle / 2.0).cos(),
            [0.0, 0.0, (small_angle / 2.0).sin()]
        );
        let measured_quat = quaternion::mul(initial_quat, error_quat);

        ekf_update_star_tracker(&mut state, measured_quat);

        // State should move toward measurement
        // The z component of quaternion vector should be non-zero
        assert!(state.attitude_quat.1[2].abs() > 1e-6);

        // Final quaternion should be normalized
        let q_len = quaternion::len(state.attitude_quat);
        assert!((q_len - 1.0).abs() < 1e-10);
    }

    #[test]
    fn test_ekf_update_sun_sensor_perfect_measurement() {
        let initial_quat = (1.0, [0.0, 0.0, 0.0]);
        let initial_bias = [0.0, 0.0, 0.0];
        let initial_cov = matrix6_scale(&matrix6_identity(), 0.01);
        let process_noise = matrix6_scale(&matrix6_identity(), 0.0001);
        let star_noise = [[STAR_TRACKER_SIGMA.powi(2), 0.0, 0.0],
                          [0.0, STAR_TRACKER_SIGMA.powi(2), 0.0],
                          [0.0, 0.0, STAR_TRACKER_SIGMA.powi(2)]];
        let sun_noise = [[SUN_SENSOR_SIGMA.powi(2), 0.0, 0.0],
                         [0.0, SUN_SENSOR_SIGMA.powi(2), 0.0],
                         [0.0, 0.0, SUN_SENSOR_SIGMA.powi(2)]];

        let mut state = ekf_initialize(
            initial_quat,
            initial_bias,
            initial_cov,
            process_noise,
            star_noise,
            sun_noise,
        );

        let original_cov_trace = (0..6).map(|i| state.p[i][i]).sum::<f64>();

        // Sun vector in inertial frame (arbitrary direction)
        let sun_inertial = [1.0, 0.0, 0.0];

        // Perfect measurement: sun vector in body frame should match prediction
        let dcm = kinematics::quat_to_dcm(&state.attitude_quat);
        let sun_body_expected = vecmath::row_mat3_transform(dcm, sun_inertial);

        ekf_update_sun_sensor(&mut state, sun_body_expected, sun_inertial);

        // Residual should be near zero, so quaternion should barely change
        let q_diff_vec = [
            state.attitude_quat.0 - initial_quat.0,
            state.attitude_quat.1[0] - initial_quat.1[0],
            state.attitude_quat.1[1] - initial_quat.1[1],
            state.attitude_quat.1[2] - initial_quat.1[2],
        ];
        let q_diff = (q_diff_vec[0]*q_diff_vec[0] + q_diff_vec[1]*q_diff_vec[1] + q_diff_vec[2]*q_diff_vec[2] + q_diff_vec[3]*q_diff_vec[3]).sqrt();
        assert!(q_diff < 1e-6);

        // Covariance should decrease
        let new_cov_trace = (0..6).map(|i| state.p[i][i]).sum::<f64>();
        assert!(new_cov_trace < original_cov_trace);
    }

    // Integration Tests - Full EKF cycles

    #[test]
    fn test_ekf_full_cycle_convergence() {
        let initial_quat = (1.0, [0.0, 0.0, 0.0]);
        let true_bias = [0.01, -0.005, 0.002];

        // Start with wrong bias estimate to test convergence
        let initial_bias = [0.02, 0.01, -0.01];
        let initial_cov = matrix6_scale(&matrix6_identity(), 0.1);
        let process_noise = matrix6_scale(&matrix6_identity(), 0.0001);
        let star_noise = [[STAR_TRACKER_SIGMA.powi(2), 0.0, 0.0],
                          [0.0, STAR_TRACKER_SIGMA.powi(2), 0.0],
                          [0.0, 0.0, STAR_TRACKER_SIGMA.powi(2)]];
        let sun_noise = [[SUN_SENSOR_SIGMA.powi(2), 0.0, 0.0],
                         [0.0, SUN_SENSOR_SIGMA.powi(2), 0.0],
                         [0.0, 0.0, SUN_SENSOR_SIGMA.powi(2)]];

        let mut state = ekf_initialize(
            initial_quat,
            initial_bias,
            initial_cov,
            process_noise,
            star_noise,
            sun_noise,
        );

        // Simulate truth model
        let mut true_quat = initial_quat;
        let true_omega = [0.01, 0.02, -0.01]; // Constant angular velocity

        // Run for 100 steps with alternating measurements
        for i in 0..100 {
            // Gyro measurement includes true bias
            let gyro_measurement = vec3_add(true_omega, true_bias);

            // Prediction step
            ekf_predict(&mut state, gyro_measurement, TEST_DT);

            // Update truth model
            let omega_matrix = [
                [0.0, -true_omega[0], -true_omega[1], -true_omega[2]],
                [true_omega[0], 0.0, true_omega[2], -true_omega[1]],
                [true_omega[1], -true_omega[2], 0.0, true_omega[0]],
                [true_omega[2], true_omega[1], -true_omega[0], 0.0],
            ];
            let q = true_quat;
            let q_vec = [q.0, q.1[0], q.1[1], q.1[2]];
            let mut q_dot = [0.0; 4];
            for ii in 0..4 {
                for jj in 0..4 {
                    q_dot[ii] += 0.5 * omega_matrix[ii][jj] * q_vec[jj];
                }
            }
            true_quat = quat_normalize((
                q.0 + q_dot[0] * TEST_DT,
                [
                    q.1[0] + q_dot[1] * TEST_DT,
                    q.1[1] + q_dot[2] * TEST_DT,
                    q.1[2] + q_dot[3] * TEST_DT,
                ],
            ));

            // Alternate between star tracker and sun sensor measurements
            if i % 2 == 0 {
                // Star tracker measurement (with small noise)
                let noise_quat = (1.0, [STAR_TRACKER_SIGMA * 0.1, -STAR_TRACKER_SIGMA * 0.05, 0.0]);
                let measured_quat = quaternion::mul(true_quat, noise_quat);
                ekf_update_star_tracker(&mut state, measured_quat);
            } else {
                // Sun sensor measurement
                let sun_inertial = [1.0, 0.0, 0.0];
                let dcm_true = kinematics::quat_to_dcm(&true_quat);
                let sun_body_true = vecmath::row_mat3_transform(dcm_true, sun_inertial);
                let sun_body_measured = vec3_add(sun_body_true, [SUN_SENSOR_SIGMA * 0.1, 0.0, 0.0]);
                ekf_update_sun_sensor(&mut state, sun_body_measured, sun_inertial);
            }
        }

        // After 100 iterations, bias estimate should have converged
        for i in 0..3 {
            assert!((state.gyro_bias[i] - true_bias[i]).abs() < 0.005,
                   "Bias[{}]: estimated {}, true {}", i, state.gyro_bias[i], true_bias[i]);
        }

        // Attitude error should be small
        let q_error = quaternion::mul(state.attitude_quat, (true_quat.0, [-true_quat.1[0], -true_quat.1[1], -true_quat.1[2]]));
        let attitude_error = 2.0 * ((q_error.1[0].powi(2) + q_error.1[1].powi(2) + q_error.1[2].powi(2)).sqrt());
        assert!(attitude_error < 0.01, "Attitude error: {} rad", attitude_error);
    }

    #[test]
    fn test_ekf_sensor_dropout() {
        let initial_quat = (1.0, [0.0, 0.0, 0.0]);
        let initial_bias = [0.0, 0.0, 0.0];
        let initial_cov = matrix6_scale(&matrix6_identity(), 0.01);
        let process_noise = matrix6_scale(&matrix6_identity(), 0.001);
        let star_noise = [[STAR_TRACKER_SIGMA.powi(2), 0.0, 0.0],
                          [0.0, STAR_TRACKER_SIGMA.powi(2), 0.0],
                          [0.0, 0.0, STAR_TRACKER_SIGMA.powi(2)]];
        let sun_noise = [[SUN_SENSOR_SIGMA.powi(2), 0.0, 0.0],
                         [0.0, SUN_SENSOR_SIGMA.powi(2), 0.0],
                         [0.0, 0.0, SUN_SENSOR_SIGMA.powi(2)]];

        let mut state = ekf_initialize(
            initial_quat,
            initial_bias,
            initial_cov,
            process_noise,
            star_noise,
            sun_noise,
        );

        let initial_cov_trace = (0..6).map(|i| state.p[i][i]).sum::<f64>();

        // Run prediction-only for several steps (simulating sensor dropout)
        for _ in 0..20 {
            let gyro_measurement = [0.01, 0.0, 0.0]; // Small rotation
            ekf_predict(&mut state, gyro_measurement, TEST_DT);
        }

        // Covariance should have grown during prediction-only period
        let dropout_cov_trace = (0..6).map(|i| state.p[i][i]).sum::<f64>();
        assert!(dropout_cov_trace > initial_cov_trace);

        // Now provide a measurement - covariance should decrease
        let current_quat = state.attitude_quat;
        ekf_update_star_tracker(&mut state, current_quat);

        let recovery_cov_trace = (0..6).map(|i| state.p[i][i]).sum::<f64>();
        assert!(recovery_cov_trace < dropout_cov_trace);
    }

    #[test]
    fn test_ekf_large_initial_error() {
        // Start with large attitude error (90 degrees around z-axis)
        let large_angle = std::f64::consts::PI / 2.0; // 90 degrees
        let initial_quat = (
            (large_angle / 2.0).cos(),
            [0.0, 0.0, (large_angle / 2.0).sin()]
        );
        let true_quat = (1.0, [0.0, 0.0, 0.0]); // Identity

        let initial_bias = [0.0, 0.0, 0.0];
        let initial_cov = matrix6_scale(&matrix6_identity(), 1.0); // Large initial uncertainty
        let process_noise = matrix6_scale(&matrix6_identity(), 0.0001);
        let star_noise = [[STAR_TRACKER_SIGMA.powi(2), 0.0, 0.0],
                          [0.0, STAR_TRACKER_SIGMA.powi(2), 0.0],
                          [0.0, 0.0, STAR_TRACKER_SIGMA.powi(2)]];
        let sun_noise = [[SUN_SENSOR_SIGMA.powi(2), 0.0, 0.0],
                         [0.0, SUN_SENSOR_SIGMA.powi(2), 0.0],
                         [0.0, 0.0, SUN_SENSOR_SIGMA.powi(2)]];

        let mut state = ekf_initialize(
            initial_quat,
            initial_bias,
            initial_cov,
            process_noise,
            star_noise,
            sun_noise,
        );

        // Run several predict/update cycles with measurements toward true state
        for _ in 0..50 {
            let gyro_measurement = [0.0, 0.0, 0.0]; // No rotation
            ekf_predict(&mut state, gyro_measurement, TEST_DT);

            // Provide measurement toward true state
            ekf_update_star_tracker(&mut state, true_quat);
        }

        // Filter should remain stable and converge (may be slower due to large initial error)
        let q_len = quaternion::len(state.attitude_quat);
        assert!((q_len - 1.0).abs() < 1e-8, "Quaternion not normalized: {}", q_len);

        // Should have moved closer to true state
        let q_error = quaternion::mul(state.attitude_quat, (true_quat.0, [-true_quat.1[0], -true_quat.1[1], -true_quat.1[2]]));
        let attitude_error = 2.0 * ((q_error.1[0].powi(2) + q_error.1[1].powi(2) + q_error.1[2].powi(2)).sqrt());
        assert!(attitude_error < 0.5, "Attitude error too large: {} rad", attitude_error); // Should have improved significantly
    }

    #[test]
    fn test_ekf_gyro_bias_estimation() {
        let initial_quat = (1.0, [0.0, 0.0, 0.0]);
        let true_bias = [0.005, -0.002, 0.001];
        let initial_bias = [0.0, 0.0, 0.0]; // Start with zero bias estimate

        let initial_cov = matrix6_scale(&matrix6_identity(), 0.1);
        let process_noise = matrix6_scale(&matrix6_identity(), 0.0001);
        let star_noise = [[STAR_TRACKER_SIGMA.powi(2), 0.0, 0.0],
                          [0.0, STAR_TRACKER_SIGMA.powi(2), 0.0],
                          [0.0, 0.0, STAR_TRACKER_SIGMA.powi(2)]];
        let sun_noise = [[SUN_SENSOR_SIGMA.powi(2), 0.0, 0.0],
                         [0.0, SUN_SENSOR_SIGMA.powi(2), 0.0],
                         [0.0, 0.0, SUN_SENSOR_SIGMA.powi(2)]];

        let mut state = ekf_initialize(
            initial_quat,
            initial_bias,
            initial_cov,
            process_noise,
            star_noise,
            sun_noise,
        );

        // Record initial bias error
        let initial_bias_error: f64 = (0..3).map(|i| (state.gyro_bias[i] - true_bias[i]).powi(2)).sum::<f64>().sqrt();

        // Run with constant bias in gyro measurements but no true rotation
        for i in 0..200 {
            // Gyro measurement with bias but no true rotation
            let gyro_measurement = true_bias;
            ekf_predict(&mut state, gyro_measurement, TEST_DT);

            // Periodic attitude measurements showing no rotation (helping to estimate bias)
            if i % 5 == 0 {
                ekf_update_star_tracker(&mut state, initial_quat);
            }
        }

        // Bias estimate should have improved significantly
        let final_bias_error: f64 = (0..3).map(|i| (state.gyro_bias[i] - true_bias[i]).powi(2)).sum::<f64>().sqrt();
        assert!(final_bias_error < initial_bias_error * 0.1,
               "Bias estimation did not converge: initial error {}, final error {}",
               initial_bias_error, final_bias_error);

        // Each bias component should be close to true value
        for i in 0..3 {
            assert!((state.gyro_bias[i] - true_bias[i]).abs() < 0.001,
                   "Bias[{}]: estimated {}, true {}", i, state.gyro_bias[i], true_bias[i]);
        }
    }
}
