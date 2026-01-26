use damped_springs::prelude::*;

#[macro_use]
extern crate approx;

macro_rules! stabilization_test {
    (
        name = $name:ident ,
        angular_freq = $af:literal ,
        damping_ratio = $dr:literal ,
        timestep = $ts:literal ,
        iterations = $iters:literal ,
        epsilon = $ep:literal ,
    ) => {
        #[test]
        fn $name() {
            let params = SpringParams::from(SpringConfig::new($af, $dr));
            let mut spring = Spring::from_equilibrium(1.0);
            assert_abs_diff_eq!(spring.position, 0.0);

            for _ in 0..$iters {
                spring.update_single(params, $ts);
            }

            assert_abs_diff_eq!(spring.position, 1.0, epsilon = $ep);
        }
    };
}

stabilization_test!(
    name = underdamped_f32,
    angular_freq = 5.0_f32,
    damping_ratio = 0.5_f32,
    timestep = 0.1,
    iterations = 32,
    epsilon = 0.001,
);

stabilization_test!(
    name = underdamped_f64,
    angular_freq = 5.0_f64,
    damping_ratio = 0.5_f64,
    timestep = 0.1,
    iterations = 32,
    epsilon = 0.001,
);

stabilization_test!(
    name = critical_f32,
    angular_freq = 5.0_f32,
    damping_ratio = 1.0_f32,
    timestep = 0.1,
    iterations = 32,
    epsilon = 0.001,
);

stabilization_test!(
    name = critical_f64,
    angular_freq = 5.0_f64,
    damping_ratio = 1.0_f64,
    timestep = 0.1,
    iterations = 32,
    epsilon = 0.001,
);

stabilization_test!(
    name = overdamped_f32,
    angular_freq = 5.0_f32,
    damping_ratio = 5.0_f32,
    timestep = 0.5,
    iterations = 32,
    epsilon = 0.001,
);

stabilization_test!(
    name = overdamped_f64,
    angular_freq = 5.0_f64,
    damping_ratio = 5.0_f64,
    timestep = 0.5,
    iterations = 32,
    epsilon = 0.001,
);
