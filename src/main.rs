//! Native Rust CLI entry point for `abelian-smoothness-prime`.

use std::env;
use std::time::Instant;

use abelian_smoothness_prime::{
    cornacchia_cm_norm_u64, factor_u64, is_b_smooth_u64, is_prime_u64, miller_rabin_big,
    run_torus_semaev_case, verify_pplus1_lucas_big, U640,
};

fn run_self_check() {
    let t0 = Instant::now();

    // 1. Verify all four Torus-Semaev counterexample cases
    let cases = [
        ("cyclotomic k=4", 1291u32, 17u32, 4u32, (1287, 6, 62, 62, 64, 64)),
        ("generic control", 1291, 19, 4, (1287, 5, 36, 36, 36, 36)),
        ("cyclotomic k=3", 1021, 73, 8, (1042, 14, 236, 210, 302, 156)),
        ("cyclotomic k=7", 257, 43, 4, (249, 11, 362, 362, 362, 362)),
    ];
    for (label, p, n, x, exp) in cases {
        let s = run_torus_semaev_case(p, n, x);
        let obs = (
            s.group_order,
            s.factor_base_size,
            s.actual,
            s.actual_bad,
            s.regular,
            s.regular_bad,
        );
        assert_eq!(obs, exp, "Torus-Semaev mismatch on {label}");
    }

    // 2. Verify 218-bit p = 2^218 - 257 Lucas (N+1) primality certificate
    let p218 = U640::ONE
        .shl_bits_checked(218)
        .unwrap()
        .sub_with_borrow(&U640::from_u64(257))
        .0;
    assert!(miller_rabin_big(&p218, 16));
    let fac218 = [
        (2u64, 8u32),
        (3, 2),
        (7, 2),
        (11, 1),
        (31, 1),
        (43, 1),
        (71, 1),
        (127, 1),
        (151, 1),
        (211, 1),
        (281, 1),
        (331, 1),
        (337, 1),
        (5419, 1),
        (29191, 1),
        (152041, 1),
        (86171, 1),
        (122921, 1),
        (106681, 1),
        (664441, 1),
        (1564921, 1),
    ]
    .map(|(q, e)| (U640::from_u64(q), e));
    assert!(verify_pplus1_lucas_big(&p218, &fac218));

    // 3. Verify 64-bit smoothness, factorization, and Cornacchia CM norm
    assert!(is_prime_u64(18_446_744_073_709_551_557));
    assert!(!is_b_smooth_u64(5003 * 5009, 5003));
    assert!(is_b_smooth_u64(5003 * 5009, 5009));
    assert_eq!(factor_u64(3 * 5003 * 5003), vec![(3, 1), (5003, 2)]);
    let (t, v) = cornacchia_cm_norm_u64(163, 1_000_003).expect("1000003 splits in Q(sqrt(-163))");
    assert_eq!(t * t + 163 * v * v, 4 * 1_000_003);

    println!(
        "abelian-smoothness-prime native Rust kernel OK in {:.3} ms",
        t0.elapsed().as_secs_f64() * 1000.0
    );
}

fn main() {
    let args: Vec<String> = env::args().skip(1).collect();
    match args.first().map(String::as_str) {
        None | Some("check") => run_self_check(),
        Some("smooth") if args.len() == 3 => {
            let n: u64 = args[1].parse().expect("u64 n");
            let b: u64 = args[2].parse().expect("u64 B");
            println!("{}", is_b_smooth_u64(n, b));
        }
        Some("factor") if args.len() == 2 => {
            let n: u64 = args[1].parse().expect("u64 n");
            println!("{:?}", factor_u64(n));
        }
        _ => {
            eprintln!("Usage: abelian-smoothness-prime [check | smooth <n> <B> | factor <n>]");
            std::process::exit(2);
        }
    }
}
