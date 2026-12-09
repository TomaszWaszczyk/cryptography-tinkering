//! Discrete Logarithm Problem (DLP) and Elliptic Curve DLP (ECDLP) on toy parameters.
//! Rust port of `examples/discrete-log.js`.
//! Run: cargo run --release   (from examples/rust)
//! Toy sizes, for learning only — never use for real keys.

use num_bigint::BigInt;
use num_traits::{One, ToPrimitive, Zero};
use std::collections::HashMap;
use std::fmt;
use std::time::Instant;

// ---------- Modular arithmetic helpers ----------

fn big(n: i64) -> BigInt {
    BigInt::from(n)
}

/// Non-negative remainder: a mod m in [0, m).
fn md(a: &BigInt, m: &BigInt) -> BigInt {
    ((a % m) + m) % m
}

/// Square-and-multiply: base^exp mod m in O(log exp) multiplications.
fn mod_pow(base: &BigInt, exp: &BigInt, m: &BigInt) -> BigInt {
    let mut result = BigInt::one();
    let mut b = md(base, m);
    let mut e = exp.clone();
    while e > BigInt::zero() {
        if (&e % 2u32).is_one() {
            result = result * &b % m;
        }
        b = &b * &b % m;
        e >>= 1;
    }
    result
}

/// Modular inverse with the extended Euclidean algorithm.
fn mod_inv(a: &BigInt, m: &BigInt) -> BigInt {
    let (mut old_r, mut r) = (md(a, m), m.clone());
    let (mut old_s, mut s) = (BigInt::one(), BigInt::zero());
    while !r.is_zero() {
        let q = &old_r / &r;
        let next_r = &old_r - &q * &r;
        old_r = std::mem::replace(&mut r, next_r);
        let next_s = &old_s - &q * &s;
        old_s = std::mem::replace(&mut s, next_s);
    }
    assert!(old_r.is_one(), "{a} has no inverse mod {m}");
    md(&old_s, m)
}

fn isqrt_ceil(n: &BigInt) -> BigInt {
    let mut x = n.sqrt();
    if &x * &x < *n {
        x += 1;
    }
    x
}

// ---------- 1. DLP in the multiplicative group Z_p^* ----------
// Problem: given prime p, generator g and h = g^x mod p, find x.

fn dlp_brute_force(g: &BigInt, h: &BigInt, p: &BigInt) -> Option<BigInt> {
    let mut acc = BigInt::one();
    let mut x = BigInt::zero();
    while x < p - 1 {
        if acc == *h {
            return Some(x);
        }
        acc = acc * g % p;
        x += 1;
    }
    None
}

/// Baby-step giant-step: O(sqrt(n)) time and memory instead of O(n).
fn dlp_bsgs(g: &BigInt, h: &BigInt, p: &BigInt) -> Option<BigInt> {
    let n = p - 1; // group order
    let m = isqrt_ceil(&n);
    let mut table: HashMap<BigInt, BigInt> = HashMap::new(); // baby steps: g^j -> j
    let mut e = BigInt::one();
    let mut j = BigInt::zero();
    while j < m {
        table.entry(e.clone()).or_insert_with(|| j.clone());
        e = e * g % p;
        j += 1;
    }
    let factor = mod_inv(&mod_pow(g, &m, p), p); // g^(-m)
    let mut gamma = h.clone();
    let mut i = BigInt::zero();
    while i < m {
        if let Some(j) = table.get(&gamma) {
            return Some(&i * &m + j);
        }
        gamma = gamma * &factor % p;
        i += 1;
    }
    None
}

// ---------- 2. Elliptic curve over F_p:  y^2 = x^3 + a*x + b ----------

#[derive(Clone, Debug, PartialEq)]
enum Point {
    /// Point at infinity O (group identity).
    Inf,
    Affine(BigInt, BigInt),
}

impl fmt::Display for Point {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        match self {
            Point::Inf => write!(f, "O (infinity)"),
            Point::Affine(x, y) => write!(f, "({x}, {y})"),
        }
    }
}

struct Curve {
    a: BigInt,
    b: BigInt,
    p: BigInt,
}

impl Curve {
    fn new(a: BigInt, b: BigInt, p: BigInt) -> Self {
        Curve { a, b, p }
    }

    fn add(&self, pt: &Point, qt: &Point) -> Point {
        let (x1, y1, x2, y2) = match (pt, qt) {
            (Point::Inf, _) => return qt.clone(),
            (_, Point::Inf) => return pt.clone(),
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => (x1, y1, x2, y2),
        };
        let p = &self.p;
        if x1 == x2 && md(&(y1 + y2), p).is_zero() {
            return Point::Inf; // P + (-P)
        }
        let lambda = if pt == qt {
            // tangent (doubling)
            md(&((big(3) * x1 * x1 + &self.a) * mod_inv(&(big(2) * y1), p)), p)
        } else {
            // chord
            md(&((y2 - y1) * mod_inv(&(x2 - x1), p)), p)
        };
        let x3 = md(&(&lambda * &lambda - x1 - x2), p);
        let y3 = md(&(&lambda * (x1 - &x3) - y1), p);
        Point::Affine(x3, y3)
    }

    /// Double-and-add: computing k*P is fast (O(log k)).
    fn mul(&self, k: &BigInt, pt: &Point) -> Point {
        let mut r = Point::Inf;
        let mut addend = pt.clone();
        let mut k = k.clone();
        while k > BigInt::zero() {
            if (&k % 2u32).is_one() {
                r = self.add(&r, &addend);
            }
            addend = self.add(&addend, &addend);
            k >>= 1;
        }
        r
    }

    fn on_curve(&self, pt: &Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Affine(x, y) => md(&(y * y - (x * x * x + &self.a * x + &self.b)), &self.p).is_zero(),
        }
    }
}

/// ECDLP: given G and Q = k*G, find k. Only generic attacks exist (brute force / BSGS / Pollard rho).
fn ecdlp_brute_force(curve: &Curve, g: &Point, q: &Point) -> Option<BigInt> {
    let mut r = Point::Inf;
    let mut k = BigInt::zero();
    loop {
        if r == *q {
            return Some(k);
        }
        r = curve.add(&r, g);
        k += 1;
        if r == Point::Inf {
            return None; // went round the whole cycle
        }
    }
}

fn point_order(curve: &Curve, g: &Point) -> BigInt {
    let mut r = g.clone();
    let mut n = BigInt::one();
    while r != Point::Inf {
        r = curve.add(&r, g);
        n += 1;
    }
    n
}

// ---------- Pollard's rho (generic: works for Z_p^* and elliptic curves) ----------
// Same O(sqrt(n)) time as BSGS but O(1) memory. Walk a pseudo-random sequence
// X_i = g^(a_i) * h^(b_i) and look for a collision X_i = X_2i (Floyd's tortoise and hare).
// From g^(a_i) h^(b_i) = g^(a_2i) h^(b_2i) and h = g^x:
//   x = (a_i - a_2i) / (b_2i - b_i)  (mod n)       -- needs n prime so we can divide.

/// A cyclic group, written multiplicatively (for a curve: op = +, pow = scalar mul).
trait Group {
    type E: Clone + PartialEq;
    fn op(&self, x: &Self::E, y: &Self::E) -> Self::E;
    fn pow(&self, x: &Self::E, k: &BigInt) -> Self::E;
    /// Splits the group into 3 sets that drive the pseudo-random walk.
    fn part(&self, x: &Self::E) -> u32;
}

/// Multiplicative group Z_p^*.
struct Zp(BigInt);

impl Group for Zp {
    type E = BigInt;
    fn op(&self, x: &BigInt, y: &BigInt) -> BigInt {
        x * y % &self.0
    }
    fn pow(&self, x: &BigInt, k: &BigInt) -> BigInt {
        mod_pow(x, k, &self.0)
    }
    fn part(&self, x: &BigInt) -> u32 {
        (x % 3u32).to_u32().unwrap()
    }
}

impl Group for Curve {
    type E = Point;
    fn op(&self, x: &Point, y: &Point) -> Point {
        self.add(x, y)
    }
    fn pow(&self, x: &Point, k: &BigInt) -> Point {
        self.mul(k, x)
    }
    fn part(&self, x: &Point) -> u32 {
        match x {
            Point::Inf => 0,
            Point::Affine(x, _) => (x % 3u32).to_u32().unwrap(),
        }
    }
}

struct RhoResult {
    x: BigInt,
    steps: u64,
    tries: u32,
}

fn pollard_rho<G: Group>(group: &G, g: &G::E, h: &G::E, n: &BigInt) -> Option<RhoResult> {
    // One step of the walk:
    //   S0: X * h  (b + 1)    S1: X^2  (2a, 2b)    S2: X * g  (a + 1)
    let step = |(x, a, b): (G::E, BigInt, BigInt)| match group.part(&x) {
        0 => (group.op(&x, h), a, md(&(b + 1), n)),
        1 => (group.op(&x, &x), md(&(a * 2), n), md(&(b * 2), n)),
        _ => (group.op(&x, g), md(&(a + 1), n), b),
    };

    for t in 0..20u32 {
        // Random-ish starting point X_0 = g^a0 * h^b0 (a different one on each retry).
        let a0 = md(&big(1 + t as i64 * 7), n);
        let b0 = md(&big(3 + t as i64 * 11), n);
        let start = group.op(&group.pow(g, &a0), &group.pow(h, &b0));
        let mut tortoise = (start, a0, b0);
        let mut hare = tortoise.clone();
        let mut steps = 0u64;
        loop {
            tortoise = step(tortoise);
            hare = step(step(hare));
            steps += 1;
            if tortoise.0 == hare.0 {
                break;
            }
        }
        let (_, a1, b1) = tortoise;
        let (_, a2, b2) = hare;
        let db = md(&(b2 - &b1), n);
        if db.is_zero() {
            continue; // useless collision, retry from another start
        }
        let x = md(&((a1 - a2) * mod_inv(&db, n)), n);
        if group.pow(g, &x) == *h {
            return Some(RhoResult { x, steps, tries: t + 1 });
        }
    }
    None
}

// ======================= Demo =======================

fn main() {
    println!("=== 1. DLP in Z_p^* ===");
    {
        let (p, g, secret) = (big(23), big(5), big(13));
        let h = mod_pow(&g, &secret, &p);
        println!("p = {p}, g = {g}, secret x = {secret}");
        println!("public h = g^x mod p = {h}");
        let powers: Vec<String> = (0..22).map(|i| format!("{g}^{i}={}", mod_pow(&g, &big(i), &p))).collect();
        println!("powers of g: {}", powers.join(" "));
        println!("brute force  -> x = {}", dlp_brute_force(&g, &h, &p).unwrap());
        println!("baby-step giant-step -> x = {}", dlp_bsgs(&g, &h, &p).unwrap());
    }

    println!("\n=== 1b. Diffie-Hellman built on DLP ===");
    {
        let (p, g) = (big(23), big(5));
        let (a, b) = (big(6), big(15)); // Alice's and Bob's private keys
        let (pa, pb) = (mod_pow(&g, &a, &p), mod_pow(&g, &b, &p));
        println!("Alice sends A = g^a = {pa}, Bob sends B = g^b = {pb}");
        println!("shared: B^a = {}, A^b = {}", mod_pow(&pb, &a, &p), mod_pow(&pa, &b, &p));
        println!("Eve must solve DLP: log_g(A) = {}", dlp_bsgs(&g, &pa, &p).unwrap());
    }

    println!("\n=== 1c. Bigger prime, BSGS still fine ===");
    {
        let (p, g, secret) = (big(1_000_000_007), big(5), big(123_456_789));
        let h = mod_pow(&g, &secret, &p);
        let t = Instant::now();
        let x = dlp_bsgs(&g, &h, &p).unwrap();
        println!("BSGS: {:?}", t.elapsed());
        println!("p = {p}, h = {h}, recovered x = {x}, check g^x = {}", mod_pow(&g, &x, &p));
    }

    let toy = Curve::new(big(2), big(2), big(17));
    let toy_g = Point::Affine(big(5), big(1));

    println!("\n=== 2. ECDLP on y^2 = x^3 + 2x + 2 over F_17 ===");
    {
        println!(
            "G = {toy_g}, on curve: {}, order n = {}",
            toy.on_curve(&toy_g),
            point_order(&toy, &toy_g)
        );
        for k in 1..=19 {
            println!("{k}G={}", toy.mul(&big(k), &toy_g));
        }
        let k = big(9);
        let q = toy.mul(&k, &toy_g);
        println!("secret k = {k}, public Q = kG = {q}");
        println!("brute force ECDLP -> k = {}", ecdlp_brute_force(&toy, &toy_g, &q).unwrap());
    }

    println!("\n=== 2b. ECDH on the toy curve ===");
    {
        let (a, b) = (big(3), big(7));
        let (pa, pb) = (toy.mul(&a, &toy_g), toy.mul(&b, &toy_g));
        println!("Alice A = aG = {pa}, Bob B = bG = {pb}");
        println!("shared: aB = {}, bA = {}", toy.mul(&a, &pb), toy.mul(&b, &pa));
    }

    println!("\n=== 2c. Pollard's rho (DLP and ECDLP) ===");
    {
        // DLP in a prime-order subgroup: p = 2q + 1 is a safe prime, g = 4 has order q.
        let q = big(1_000_000_289);
        let p = &q * 2 + 1;
        let (g, secret) = (big(4), big(987_654_321));
        let h = mod_pow(&g, &secret, &p);
        let t = Instant::now();
        let r = pollard_rho(&Zp(p.clone()), &g, &h, &q).unwrap();
        println!("rho in Z_p^*: {:?}", t.elapsed());
        println!("p = {p}, subgroup order q = {q}, h = {h}");
        println!(
            "recovered x = {} after {} steps (try {}); sqrt(q) ≈ {}",
            r.x,
            r.steps,
            r.tries,
            isqrt_ceil(&q)
        );
        println!("memory used: a few numbers, vs a ~31 600-entry table for BSGS");
    }
    {
        // ECDLP on the toy curve (n = 19 is prime).
        let q = toy.mul(&big(9), &toy_g);
        let r = pollard_rho(&toy, &toy_g, &q, &big(19)).unwrap();
        println!("toy curve: Q = {q}, rho -> k = {} after {} steps (try {})", r.x, r.steps, r.tries);
    }

    println!("\n=== 3. secp256k1 (real size): kG is instant, recovering k is infeasible ===");
    {
        let hex = |s: &str| BigInt::parse_bytes(s.as_bytes(), 16).unwrap();
        let p = (BigInt::one() << 256) - (BigInt::one() << 32) - 977;
        let curve = Curve::new(big(0), big(7), p);
        let g = Point::Affine(
            hex("79be667ef9dcbbac55a06295ce870b07029bfcdb2dce28d959f2815b16f81798"),
            hex("483ada7726a3c4655da4fbfc0e1108a8fd17b448a68554199c47d08ffb10d4b8"),
        );
        let k = hex("c0ffee1234567890deadbeef");
        let t = Instant::now();
        let q = curve.mul(&k, &g);
        println!("k*G on secp256k1: {:?}", t.elapsed());
        if let Point::Affine(x, _) = &q {
            println!("Q.x = 0x{}", x.to_str_radix(16));
        }
        println!("Generic attack (Pollard rho) needs ~sqrt(n) ≈ 2^128 group operations.");
    }
}
