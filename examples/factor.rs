//! Factor one number with the Rust crate: `cargo run --example factor -- 889`.
//!
//! Without arguments it factors 889.  Tries the ladder first (cheap for small `n`), then
//! `lehman`, then the cut ladder when the ladder would walk past rung 3.

fn main() {
    let n: u64 = std::env::args()
        .nth(1)
        .and_then(|s| s.parse().ok())
        .unwrap_or(889);
    let f = nary::ladder(n).or_else(|| nary::lehman(n));
    match f {
        Some(f) => println!(
            "{n} = {} * {} (rung {}, {} nodes tested)",
            f.a, f.b, f.width, f.tested
        ),
        None => println!("{n} is prime"),
    }
}
