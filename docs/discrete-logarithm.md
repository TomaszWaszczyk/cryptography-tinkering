# Discrete Logarithm Problem (DLP) and Elliptic Curve DLP (ECDLP)

Both problems rest on the same idea: one operation is cheap to do and very hard to undo.
That one-way property is what Diffie-Hellman, ElGamal, DSA, ECDSA, Schnorr and EdDSA are built on.

Runnable code for every example below, in two languages that print the same output:

```bash
node examples/discrete-log.js                 # JavaScript (BigInt, no dependencies)
cd examples/rust && cargo run --release       # Rust (num-bigint), see examples/rust/src/main.rs
```

---

## 1. The Discrete Logarithm Problem (DLP)

### Definition

Take a cyclic group `G` of order `n` with a generator `g`. Every element `h` of the group can be written as

```
h = g^x        for exactly one x in {0, 1, ..., n-1}
```

**DLP:** given `g` and `h`, find `x`. We write `x = log_g(h)`.

The usual group is the multiplicative group of integers modulo a prime, `Z_p^*`:

```
h = g^x mod p
```

- **Easy direction:** computing `g^x mod p` takes about `log2(x)` multiplications (square-and-multiply).
- **Hard direction:** recovering `x` from `h`. Unlike the real logarithm, `g^x mod p` jumps around with no order, so you cannot get closer step by step.

### Worked example: p = 23, g = 5

`5` is a generator of `Z_23^*` (its powers produce all 22 non-zero residues):

| x       | 0 | 1 | 2 | 3  | 4 | 5  | 6 | 7  | 8  | 9  | 10 | 11 | 12 | 13 | 14 | 15 | 16 | 17 | 18 | 19 | 20 | 21 |
|---------|---|---|---|----|---|----|---|----|----|----|----|----|----|----|----|----|----|----|----|----|----|----|
| 5^x mod 23 | 1 | 5 | 2 | 10 | 4 | 20 | 8 | 17 | 16 | 11 | 9  | 22 | 18 | 21 | 13 | 19 | 3  | 15 | 6  | 7  | 12 | 14 |

Question: **for which `x` is `5^x ≡ 21 (mod 23)`?** From the table, `x = 13`.

Check with square-and-multiply: `13 = 0b1101`, so `5^13 = 5^8 · 5^4 · 5^1`:

```
5^1 = 5
5^2 = 25 ≡ 2
5^4 = 2^2 = 4
5^8 = 4^2 = 16
5^13 = 16 · 4 · 5 = 320 ≡ 320 - 13·23 = 21  ✓
```

Going forward took 3 squarings and 2 multiplications. Going backward meant searching the table.
With a 2048-bit `p` the table would have about 2^2048 entries.

### Attacks

| Algorithm | Cost | Notes |
|---|---|---|
| Brute force | `O(n)` | try `g^0, g^1, ...` until you hit `h` |
| Baby-step giant-step (Shanks) | `O(√n)` time and memory | a time-memory trade-off |
| Pollard's rho | `O(√n)` time, `O(1)` memory | used in practice for generic groups |
| Pohlig-Hellman | `O(Σ √qᵢ)` over the prime factors `qᵢ` of `n` | breaks groups whose order has only small factors, so we use a large prime-order subgroup |
| Index calculus / Number Field Sieve | sub-exponential, `L_p[1/3]` | works only in `Z_p^*` and finite fields, **not** on elliptic curves |

Because of index calculus, `Z_p^*` needs large moduli: **2048-3072 bits** for about 112-128-bit security.

### Example: baby-step giant-step on p = 23

Solve `5^x ≡ 21 (mod 23)`. The group order is `n = 22` and `m = ⌈√22⌉ = 5`. Write `x = i·m + j`.

1. **Baby steps:** store `g^j` for `j = 0..4`: `{1:0, 5:1, 2:2, 10:3, 4:4}`.
2. **Giant steps:** `g^(-m) = 5^(-5) = 20^(-1) ≡ 15 (mod 23)`. Starting from `γ = h`, multiply by 15 until `γ` is in the table:
   - `i = 0`: γ = 21, not in the table
   - `i = 1`: γ = 21·15 = 315 ≡ 16, not in the table
   - `i = 2`: γ = 16·15 = 240 ≡ 10, **found, j = 3**
3. `x = 2·5 + 3 = 13` ✓

The script runs the same algorithm on `p = 1 000 000 007` and recovers a 30-bit secret in a few milliseconds.
At that size `√n ≈ 31 600` steps is nothing. At 256 bits it would be 2^128.

### Example: Pollard's rho

Pollard's rho also takes about `√n` steps but needs almost no memory. It walks a pseudo-random sequence

```
X_i = g^(a_i) · h^(b_i)
```

and splits the group into three sets. Depending on which set `X` is in, the next step is `X·h`, `X²` or `X·g`, and the exponents `a, b` are updated to match.
Because the group is finite, the walk eventually cycles; its path is shaped like the letter ρ.
Floyd's tortoise-and-hare finds the cycle: one pointer moves one step at a time, the other two steps, until `X_i = X_2i`. Then

```
g^(a_i) h^(b_i) = g^(a_2i) h^(b_2i)   ⇒   x = (a_i − a_2i) / (b_2i − b_i)   (mod n)
```

Dividing mod `n` requires `n` to be prime, so the script works in a prime-order subgroup: the safe prime `p = 2q + 1 = 2 000 000 579` with `g = 4` of order `q = 1 000 000 289`.
It recovers a 30-bit secret in about 32 000 steps (`√q ≈ 31 600`) while storing only a few numbers.
The same function, given point addition instead of multiplication, solves the toy ECDLP below. Pollard's rho is the best known attack on well-chosen elliptic curves.

### Where it is used: Diffie-Hellman

```
public:  p = 23, g = 5
Alice:   a = 6   →  A = 5^6  mod 23 = 8
Bob:     b = 15  →  B = 5^15 mod 23 = 19
shared:  B^a = 19^6 mod 23 = 2  =  A^b = 8^15 mod 23 = 2
```

An eavesdropper (Eve) sees `p, g, A, B`. To get the shared secret she has to solve `log_5(8)` (= 6), which is a DLP.
Strictly, she needs the *Computational Diffie-Hellman* problem, which is believed to be as hard.

---

## 2. The Elliptic Curve Discrete Logarithm Problem (ECDLP)

### The group

An elliptic curve over a prime field `F_p` is the set of points

```
E: y² = x³ + a·x + b   (mod p)
```

together with a "point at infinity" `O`, which acts as the identity element.
Points are added with the chord-and-tangent rule. For `P = (x₁, y₁)` and `Q = (x₂, y₂)`:

```
λ = (y₂ - y₁) / (x₂ - x₁)        if P ≠ Q   (chord)
λ = (3x₁² + a) / (2y₁)           if P = Q   (tangent, "point doubling")

x₃ = λ² - x₁ - x₂
y₃ = λ(x₁ - x₃) - y₁
```

All division is a modular inverse mod `p`. Repeated addition gives **scalar multiplication**:

```
k·G = G + G + ... + G   (k times)
```

Double-and-add computes it in `O(log k)` steps.

### Definition

**ECDLP:** given a base point `G` of prime order `n` and a point `Q = k·G`, find `k`.

In ECC, `k` is the **private key** and `Q` is the **public key**.

### Worked example: y² = x³ + 2x + 2 over F₁₇, G = (5, 1)

First check that `G` is on the curve: `1² = 1` and `5³ + 2·5 + 2 = 137 = 8·17 + 1 ≡ 1` ✓

Compute `2G` (doubling):

```
λ  = (3·5² + 2) / (2·1) = 77 / 2 ≡ 9 · 2⁻¹ ≡ 9 · 9 = 81 ≡ 13   (mod 17)
x₃ = 13² - 5 - 5 = 159 ≡ 6
y₃ = 13·(5 - 6) - 1 = -14 ≡ 3
2G = (6, 3)
```

All multiples of `G` (the subgroup has prime order `n = 19`):

| k  | k·G      | k  | k·G       |
|----|----------|----|-----------|
| 1  | (5, 1)   | 11 | (13, 10)  |
| 2  | (6, 3)   | 12 | (0, 11)   |
| 3  | (10, 6)  | 13 | (16, 4)   |
| 4  | (3, 1)   | 14 | (9, 1)    |
| 5  | (9, 16)  | 15 | (3, 16)   |
| 6  | (16, 13) | 16 | (10, 11)  |
| 7  | (0, 6)   | 17 | (6, 14)   |
| 8  | (13, 7)  | 18 | (5, 16)   |
| 9  | (7, 6)   | 19 | O         |
| 10 | (7, 11)  |    |           |

Question: **for which `k` is `k·G = (7, 6)`?** Answer: `k = 9`.

The points jump around the plane with no visible pattern. `(9, 16)` comes right after `(3, 1)`, and nothing about the coordinates gives away `k`.
Also note that `18G = (5, 16) = -G`, the mirror image of `G`, because `18G + G = 19G = O`.

### Where it is used: ECDH

```
Alice: a = 3 → A = 3G = (10, 6)
Bob:   b = 7 → B = 7G = (0, 6)
shared: a·B = 3·(0, 6) = (6, 3) = b·A = 7·(10, 6)
```

ECDSA, Schnorr/BIP-340 and EdDSA (Ed25519) use the same building block, `Q = k·G`, for their keys.

### Real size: secp256k1 (Bitcoin, Ethereum)

```
p = 2²⁵⁶ - 2³² - 977
E: y² = x³ + 7
n ≈ 2²⁵⁶
```

The script computes `k·G` on secp256k1 in a few milliseconds with plain BigInt code, and checks the result against the `elliptic` library used in [`index.js`](../index.js).
Recovering `k` with the best known generic algorithm (Pollard's rho) takes about `√n ≈ 2¹²⁸` point operations, far out of reach of any classical computer.

---

## 3. DLP vs ECDLP

| | DLP in `Z_p^*` | ECDLP |
|---|---|---|
| Group element | integer mod `p` | point `(x, y)` on a curve |
| Group operation | multiplication | point addition |
| "Easy" direction | `g^x` (square-and-multiply) | `k·G` (double-and-add) |
| Best classical attack | Index calculus / NFS (**sub-exponential**) | Pollard's rho (**fully exponential**, `√n`) |
| Key size for ~128-bit security | ~3072-bit `p` | ~256-bit curve |
| Examples | DH (RFC 3526 groups), DSA, ElGamal | ECDH, ECDSA, Ed25519, X25519 |

**Why ECC keys are so much smaller:** index calculus relies on factoring group elements over a "factor base" of small primes.
Points on a curve have no comparable notion of "small", so for well-chosen curves only generic `O(√n)` attacks are known.

### When ECDLP becomes easy (bad curves)

- **Smooth group order**: Pohlig-Hellman breaks the problem into small subproblems. Use a curve whose order is a large prime (or a prime times a small cofactor).
- **Anomalous curves** (`#E(F_p) = p`): Smart's attack solves ECDLP in polynomial time.
- **Low embedding degree** (e.g. supersingular curves): the MOV/Frey-Rück attack maps ECDLP into a finite field DLP, where index calculus applies.
- **Invalid-curve / twist attacks**: an implementation that doesn't check that input points are on the curve can leak the key.
- **Weak randomness in signatures**: reusing or biasing the ECDSA nonce reveals the private key without solving ECDLP at all (PlayStation 3, 2010).

[SafeCurves](https://safecurves.cr.yp.to) lists these criteria for real curves.

### Quantum note

**Shor's algorithm** solves both DLP and ECDLP in polynomial time on a large fault-tolerant quantum computer.
This is the reason for the move to post-quantum cryptography (ML-KEM, ML-DSA). See the [PQC resources](https://cryptography101.ca/pqc/).

---

## References

- Hoffstein, Pipher, Silverman: *An Introduction to Mathematical Cryptography*, ch. 2 (DLP) and ch. 6 (elliptic curves)
- Menezes, van Oorschot, Vanstone: *Handbook of Applied Cryptography*, §3.6 (DLP algorithms)
- SEC 2: Recommended Elliptic Curve Domain Parameters (secp256k1)
- https://safecurves.cr.yp.to
