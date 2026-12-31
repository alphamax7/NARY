//! `nary N` — factor one number with the digit ladder.
//!
//! ```text
//! nary 889                      7 * 127 (rung 1, 3 nodes tested)
//! nary --progress 899           same, with a progress bar on stderr
//! nary --method lehman 899      deterministic O(n^(1/3)) instead of the ladder
//! nary --method cut 1009*1013   the cut ladder finished by Coppersmith
//! ```

use std::io::Write;
use std::time::{Duration, Instant};

use nary::lattice::{ladder_big, BigInt};
use nary::{ladder_sieve, ladder_stream, ladder_wheel, lattice, lehman};

#[cfg(unix)]
extern "C" {
    fn isatty(fd: i32) -> i32;
}

/// True when stderr is a terminal (the progress bar then redraws in place).
fn stderr_is_tty() -> bool {
    #[cfg(unix)]
    {
        unsafe { isatty(2) != 0 }
    }
    #[cfg(not(unix))]
    {
        false
    }
}

/// Width of the progress bar in characters.
const BAR_WIDTH: usize = 30;

/// `1234567` -> `1,234,567`.
fn commas(n: u64) -> String {
    let digits = n.to_string();
    let mut out = String::with_capacity(digits.len() + digits.len() / 3);
    for (i, ch) in digits.chars().enumerate() {
        if i > 0 && (digits.len() - i) % 3 == 0 {
            out.push(',');
        }
        out.push(ch);
    }
    out
}

/// A throttled progress bar on stderr: at most one update every 0.2 s.
///
/// ```text
/// rung 9 [#################-------------]  56.7%  226,800,000/400,000,000  4.0s  eta 3.1s
/// ```
struct Progress {
    start: Instant,
    last: Instant,
    tty: bool,
    rung: u32,
}

impl Progress {
    fn new() -> Progress {
        let now = Instant::now();
        Progress { start: now, last: now, tty: stderr_is_tty(), rung: 0 }
    }

    fn report(&mut self, width: u32, tested: u64, size: u64) {
        let now = Instant::now();
        if now.duration_since(self.last) < Duration::from_millis(200) {
            return;
        }
        self.last = now;
        let frac = if size > 0 { (tested as f64 / size as f64).min(1.0) } else { 1.0 };
        let filled = (frac * BAR_WIDTH as f64).round() as usize;
        let bar = format!("{}{}", "#".repeat(filled), "-".repeat(BAR_WIDTH - filled));
        let elapsed = now.duration_since(self.start).as_secs_f64();
        let eta = if frac > 0.0 { elapsed * (1.0 - frac) / frac } else { 0.0 };
        let line = format!(
            "rung {width} [{bar}] {pct:5.1}%  {done}/{total}  {elapsed:.1}s  eta {eta:.1}s",
            pct = 100.0 * frac,
            done = commas(tested),
            total = commas(size),
        );
        let mut err = std::io::stderr();
        if self.tty {
            if width != self.rung && self.rung != 0 {
                let _ = writeln!(err); // leave the finished rung's bar on screen
            }
            let _ = write!(err, "\r{line}");
        } else {
            let _ = writeln!(err, "{line}");
        }
        self.rung = width;
        let _ = err.flush();
    }

    fn finish(&mut self) {
        if self.tty {
            let mut err = std::io::stderr();
            let _ = writeln!(err);
            let _ = err.flush();
        }
    }
}

const HELP: &str = "\
usage: nary [OPTIONS] N

Factor N with the least-significant-digit ladder.

Options:
  -p, --progress     show a progress bar on stderr (ladder and big methods)
  -m, --method M     ladder (default), stream, sieve, wheel, lehman, cut or big
      --wheel W      wheel modulus for --method wheel (default 30030, a multiple of 30)
  -h, --help         show this help
";

const USAGE: &str = "usage: nary [--progress] [--method ladder|stream|sieve|wheel|lehman|cut|big] [--wheel W] N";

/// The parsed command line.
#[derive(Debug, PartialEq, Eq)]
struct Opts {
    progress: bool,
    method: String,
    wheel: u64,
    /// The number as typed (the `big` method needs it beyond u64).
    number: String,
}

/// Parse the arguments; `Err` is the message to print (``HELP`` handled by the caller).
fn parse(args: &[String]) -> Result<Opts, String> {
    let mut progress = false;
    let mut method = String::from("ladder");
    let mut wheel: u64 = 30030;
    let mut rest: Vec<String> = Vec::new();
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-p" | "--progress" => progress = true,
            "-h" | "--help" => return Err(HELP.to_string()),
            "-m" | "--method" => {
                i += 1;
                if i >= args.len() {
                    return Err(USAGE.to_string());
                }
                method = args[i].clone();
            }
            "--wheel" => {
                i += 1;
                if i >= args.len() {
                    return Err(USAGE.to_string());
                }
                wheel = args[i].parse().map_err(|_| format!("not an integer: {}", args[i]))?;
            }
            other => rest.push(other.to_string()),
        }
        i += 1;
    }
    if rest.len() != 1 {
        return Err(USAGE.to_string());
    }
    let text = rest[0].trim().to_string();
    if text.is_empty() || !text.bytes().all(|b| b.is_ascii_digit()) {
        return Err(format!("not an integer: {}", rest[0]));
    }
    Ok(Opts { progress, method, wheel, number: text })
}

/// The number as a `u64`, or the message to print.
fn as_u64(number: &str) -> Result<u64, String> {
    number.parse().map_err(|_| {
        format!(
            "too large for u64: {} (max {}, {} digits); use --method big for the BigInt ladder",
            number,
            u64::MAX,
            number.len()
        )
    })
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let opts = match parse(&args) {
        Ok(o) => o,
        Err(msg) => {
            if msg == HELP {
                print!("{HELP}");
                return;
            }
            eprintln!("{msg}");
            std::process::exit(2);
        }
    };
    if opts.method == "big" {
        let big = match BigInt::from_decimal(&opts.number) {
            Some(v) => v,
            None => {
                eprintln!("not an integer: {}", opts.number);
                std::process::exit(2);
            }
        };
        if opts.number.len() > 12 {
            eprintln!(
                "note: the big ladder needs about isqrt(n) = {} divisions; use the Python --rho for a fast factor",
                nary::lattice::isqrt_big(&big).to_text()
            );
        }
        let mut pr = Progress::new();
        let found = if opts.progress {
            nary::lattice::ladder_big_with(&big, |w, t, s| pr.report(w, t, s))
        } else {
            ladder_big(&big)
        };
        if opts.progress {
            pr.finish();
        }
        match found {
            Some(f) => println!(
                "{} * {} (rung {}, {} nodes tested)",
                f.a.to_text(),
                f.b.to_text(),
                f.width,
                f.tested
            ),
            None => println!("{} is prime", opts.number),
        }
        return;
    }
    let n = match as_u64(&opts.number) {
        Ok(v) => v,
        Err(msg) => {
            eprintln!("{msg}");
            std::process::exit(2);
        }
    };
    if n < 4 {
        println!("{n} has no factor pair (n < 4)");
        return;
    }

    let mut pr = Progress::new();
    let found = match opts.method.as_str() {
        "ladder" => {
            if opts.progress {
                nary::ladder_with(n, |w, t, s| pr.report(w, t, s))
            } else {
                nary::ladder(n)
            }
        }
        "stream" => ladder_stream(n),
        "sieve" => ladder_sieve(n),
        "wheel" => ladder_wheel(n, opts.wheel),
        "lehman" => lehman(n),
        "cut" => lattice::ladder_cut(n),
        other => {
            eprintln!("unknown method: {other}");
            std::process::exit(2);
        }
    };
    if opts.progress {
        pr.finish();
    }
    match found {
        // lehman reports width 0: it is not a ladder rung
        Some(f) if f.width == 0 => println!("{} * {} ({} nodes tested)", f.a, f.b, f.tested),
        Some(f) => println!("{} * {} (rung {}, {} nodes tested)", f.a, f.b, f.width, f.tested),
        None => println!("{n} is prime"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn a(v: &[&str]) -> Vec<String> {
        v.iter().map(|s| s.to_string()).collect()
    }

    #[test]
    fn parses_the_plain_form() {
        let o = parse(&a(&["889"])).unwrap();
        assert_eq!(o, Opts { progress: false, method: "ladder".into(), wheel: 30030, number: "889".into() });
    }

    #[test]
    fn parses_flags_anywhere() {
        let o = parse(&a(&["--progress", "899"])).unwrap();
        assert!(o.progress);
        assert_eq!(o.number, "899");
        let o = parse(&a(&["899", "-p", "--method", "lehman", "--wheel", "210"])).unwrap();
        assert_eq!((o.progress, o.method.as_str(), o.wheel), (true, "lehman", 210));
    }

    #[test]
    fn a_number_above_u64_says_so() {
        // parse accepts any digit string; as_u64 refuses what does not fit
        let o = parse(&a(&["1385714527346956804281479401"])).unwrap();
        assert_eq!(o.number, "1385714527346956804281479401");
        let e = as_u64(&o.number).unwrap_err();
        assert!(e.starts_with("too large for u64: 1385714527346956804281479401"), "{e}");
        assert!(e.contains("--method big"));
        // 20 digits can still be out of range (18446744073709551615 is the max)
        assert!(as_u64("18446744073709551616").is_err());
        assert_eq!(as_u64("18446744073709551615"), Ok(u64::MAX));
        assert_eq!(parse(&a(&["abc"])), Err("not an integer: abc".to_string()));
    }

    #[test]
    fn rejects_bad_arguments() {
        assert_eq!(parse(&a(&[])), Err(USAGE.to_string()));
        assert_eq!(parse(&a(&["abc"])), Err("not an integer: abc".to_string()));
        assert_eq!(parse(&a(&["1", "2"])), Err(USAGE.to_string()));
        assert_eq!(parse(&a(&["--wheel", "x", "9"])), Err("not an integer: x".to_string()));
        assert!(parse(&a(&["-h"])).unwrap_err().starts_with("usage: nary [OPTIONS] N"));
    }
}
