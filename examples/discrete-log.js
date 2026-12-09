// Discrete Logarithm Problem (DLP) and Elliptic Curve DLP (ECDLP) on toy parameters.
// Run: node examples/discrete-log.js
// Uses BigInt only, no dependencies. Toy sizes, for learning only — never use for real keys.

// ---------- Modular arithmetic helpers ----------
const mod = (a, m) => ((a % m) + m) % m;

function modPow(base, exp, m) {
  let result = 1n;
  base = mod(base, m);
  while (exp > 0n) {
    if (exp & 1n) result = (result * base) % m;
    base = (base * base) % m;
    exp >>= 1n;
  }
  return result;
}

function modInv(a, m) {
  // Extended Euclid
  let [oldR, r] = [mod(a, m), m];
  let [oldS, s] = [1n, 0n];
  while (r !== 0n) {
    const q = oldR / r;
    [oldR, r] = [r, oldR - q * r];
    [oldS, s] = [s, oldS - q * s];
  }
  if (oldR !== 1n) throw new Error(`${a} has no inverse mod ${m}`);
  return mod(oldS, m);
}

const isqrtCeil = (n) => {
  let x = BigInt(Math.ceil(Math.sqrt(Number(n))));
  while (x * x < n) x++;
  return x;
};

// ---------- 1. DLP in the multiplicative group Z_p^* ----------
// Problem: given prime p, generator g and h = g^x mod p, find x.

function dlpBruteForce(g, h, p) {
  let acc = 1n;
  for (let x = 0n; x < p - 1n; x++) {
    if (acc === h) return x;
    acc = (acc * g) % p;
  }
  return null;
}

// Baby-step giant-step: O(sqrt(n)) time and memory instead of O(n).
function dlpBSGS(g, h, p) {
  const n = p - 1n; // group order
  const m = isqrtCeil(n);
  const table = new Map(); // baby steps: g^j -> j
  let e = 1n;
  for (let j = 0n; j < m; j++) {
    if (!table.has(e)) table.set(e, j);
    e = (e * g) % p;
  }
  const factor = modInv(modPow(g, m, p), p); // g^(-m)
  let gamma = h;
  for (let i = 0n; i < m; i++) {
    if (table.has(gamma)) return i * m + table.get(gamma);
    gamma = (gamma * factor) % p;
  }
  return null;
}

// ---------- 2. Elliptic curve over F_p:  y^2 = x^3 + a*x + b ----------
const INF = null; // point at infinity (group identity)

function makeCurve(a, b, p) {
  const eq = (P, Q) => P === Q || (P && Q && P.x === Q.x && P.y === Q.y);

  function add(P, Q) {
    if (P === INF) return Q;
    if (Q === INF) return P;
    if (P.x === Q.x && mod(P.y + Q.y, p) === 0n) return INF; // P + (-P)
    const lambda = eq(P, Q)
      ? mod((3n * P.x * P.x + a) * modInv(2n * P.y, p), p) // tangent (doubling)
      : mod((Q.y - P.y) * modInv(Q.x - P.x, p), p); // chord
    const x = mod(lambda * lambda - P.x - Q.x, p);
    const y = mod(lambda * (P.x - x) - P.y, p);
    return { x, y };
  }

  // Double-and-add: computing k*G is fast (O(log k)).
  function mul(k, P) {
    let R = INF;
    let addend = P;
    while (k > 0n) {
      if (k & 1n) R = add(R, addend);
      addend = add(addend, addend);
      k >>= 1n;
    }
    return R;
  }

  const onCurve = (P) => P === INF || mod(P.y * P.y - (P.x ** 3n + a * P.x + b), p) === 0n;

  return { a, b, p, add, mul, eq, onCurve };
}

// ECDLP: given G and Q = k*G, find k. Only generic attacks exist (brute force / BSGS / Pollard rho).
function ecdlpBruteForce(curve, G, Q) {
  let R = INF;
  for (let k = 0n; ; k++) {
    if (curve.eq(R, Q)) return k;
    R = curve.add(R, G);
    if (R === INF && k > 0n) return null; // went round the whole cycle
  }
}

function pointOrder(curve, G) {
  let R = G;
  let n = 1n;
  while (R !== INF) {
    R = curve.add(R, G);
    n++;
  }
  return n;
}

// ---------- Pollard's rho (generic: works for Z_p^* and elliptic curves) ----------
// Same O(sqrt(n)) time as BSGS but O(1) memory. Walk a pseudo-random sequence
// X_i = g^(a_i) * h^(b_i) and look for a collision X_i = X_2i (Floyd's tortoise and hare).
// From g^(a_i) h^(b_i) = g^(a_2i) h^(b_2i) and h = g^x:
//   x = (a_i - a_2i) / (b_2i - b_i)  (mod n)       -- needs n prime so we can divide.
//
// group: { op(X, Y), pow(X, k), eq(X, Y), id, part(X) -> 0|1|2 }
function pollardRho(group, g, h, n, { maxTries = 20 } = {}) {
  const { op, pow, eq } = group;

  // One step of the walk. The group is split into 3 sets by part(X):
  //   S0: X * h  (b + 1)    S1: X^2  (2a, 2b)    S2: X * g  (a + 1)
  const step = ([X, a, b]) => {
    switch (group.part(X)) {
      case 0: return [op(X, h), a, mod(b + 1n, n)];
      case 1: return [op(X, X), mod(2n * a, n), mod(2n * b, n)];
      default: return [op(X, g), mod(a + 1n, n), b];
    }
  };

  for (let t = 0; t < maxTries; t++) {
    // Random-ish starting point X_0 = g^a0 * h^b0 (a different one on each retry).
    const a0 = BigInt(1 + t * 7) % n, b0 = BigInt(3 + t * 11) % n;
    let tortoise = [op(pow(g, a0), pow(h, b0)), a0, b0];
    let hare = tortoise;
    let steps = 0;
    do {
      tortoise = step(tortoise);
      hare = step(step(hare));
      steps++;
    } while (!eq(tortoise[0], hare[0]));

    const [, a1, b1] = tortoise;
    const [, a2, b2] = hare;
    const db = mod(b2 - b1, n);
    if (db === 0n) continue; // useless collision, retry from another start
    const x = mod((a1 - a2) * modInv(db, n), n);
    if (eq(pow(g, x), h)) return { x, steps, tries: t + 1 };
  }
  return null;
}

// Adapter: multiplicative group Z_p^*
const zpGroup = (p) => ({
  op: (X, Y) => (X * Y) % p,
  pow: (X, k) => modPow(X, k, p),
  eq: (X, Y) => X === Y,
  part: (X) => Number(X % 3n),
});

// Adapter: elliptic curve points (written additively: op = +, pow = scalar mul)
const ecGroup = (curve) => ({
  op: curve.add,
  pow: (P, k) => curve.mul(k, P),
  eq: curve.eq,
  part: (P) => (P === INF ? 0 : Number(P.x % 3n)),
});

const fmt = (P) => (P === INF ? 'O (infinity)' : `(${P.x}, ${P.y})`);

// ======================= Demo =======================
console.log('=== 1. DLP in Z_p^* ===');
{
  const p = 23n, g = 5n, secret = 13n;
  const h = modPow(g, secret, p);
  console.log(`p = ${p}, g = ${g}, secret x = ${secret}`);
  console.log(`public h = g^x mod p = ${h}`);
  console.log('powers of g:', [...Array(22).keys()].map((i) => `${g}^${i}=${modPow(g, BigInt(i), p)}`).join(' '));
  console.log(`brute force  -> x = ${dlpBruteForce(g, h, p)}`);
  console.log(`baby-step giant-step -> x = ${dlpBSGS(g, h, p)}`);
}

console.log('\n=== 1b. Diffie-Hellman built on DLP ===');
{
  const p = 23n, g = 5n;
  const a = 6n, b = 15n; // Alice's and Bob's private keys
  const A = modPow(g, a, p), B = modPow(g, b, p);
  console.log(`Alice sends A = g^a = ${A}, Bob sends B = g^b = ${B}`);
  console.log(`shared: B^a = ${modPow(B, a, p)}, A^b = ${modPow(A, b, p)}`);
  console.log(`Eve must solve DLP: log_g(A) = ${dlpBSGS(g, A, p)}`);
}

console.log('\n=== 1c. Bigger prime, BSGS still fine ===');
{
  const p = 1000000007n, g = 5n, secret = 123456789n;
  const h = modPow(g, secret, p);
  console.time('BSGS');
  const x = dlpBSGS(g, h, p);
  console.timeEnd('BSGS');
  console.log(`p = ${p}, h = ${h}, recovered x = ${x}, check g^x = ${modPow(g, x, p)}`);
}

console.log('\n=== 2. ECDLP on y^2 = x^3 + 2x + 2 over F_17 ===');
{
  const curve = makeCurve(2n, 2n, 17n);
  const G = { x: 5n, y: 1n };
  console.log(`G = ${fmt(G)}, on curve: ${curve.onCurve(G)}, order n = ${pointOrder(curve, G)}`);
  const multiples = [];
  for (let k = 1n; k <= 19n; k++) multiples.push(`${k}G=${fmt(curve.mul(k, G))}`);
  console.log(multiples.join('\n'));
  const k = 9n;
  const Q = curve.mul(k, G);
  console.log(`secret k = ${k}, public Q = kG = ${fmt(Q)}`);
  console.log(`brute force ECDLP -> k = ${ecdlpBruteForce(curve, G, Q)}`);
}

console.log('\n=== 2b. ECDH on the toy curve ===');
{
  const curve = makeCurve(2n, 2n, 17n);
  const G = { x: 5n, y: 1n };
  const a = 3n, b = 7n;
  const A = curve.mul(a, G), B = curve.mul(b, G);
  console.log(`Alice A = aG = ${fmt(A)}, Bob B = bG = ${fmt(B)}`);
  console.log(`shared: aB = ${fmt(curve.mul(a, B))}, bA = ${fmt(curve.mul(b, A))}`);
}

console.log('\n=== 2c. Pollard\'s rho (DLP and ECDLP) ===');
{
  // DLP in a prime-order subgroup: p = 2q + 1 is a safe prime, g = 4 has order q.
  const q = 1000000289n, p = 2n * q + 1n, g = 4n, secret = 987654321n;
  const h = modPow(g, secret, p);
  console.time('rho in Z_p^*');
  const r = pollardRho(zpGroup(p), g, h, q);
  console.timeEnd('rho in Z_p^*');
  console.log(`p = ${p}, subgroup order q = ${q}, h = ${h}`);
  console.log(`recovered x = ${r.x} after ${r.steps} steps (try ${r.tries}); sqrt(q) ≈ ${isqrtCeil(q)}`);
  console.log('memory used: a few numbers, vs a ~31 600-entry table for BSGS');
}
{
  // ECDLP on the toy curve (n = 19 is prime).
  const curve = makeCurve(2n, 2n, 17n);
  const G = { x: 5n, y: 1n };
  const Q = curve.mul(9n, G);
  const r = pollardRho(ecGroup(curve), G, Q, 19n);
  console.log(`toy curve: Q = ${fmt(Q)}, rho -> k = ${r.x} after ${r.steps} steps (try ${r.tries})`);
}

console.log('\n=== 3. secp256k1 (real size): kG is instant, recovering k is infeasible ===');
{
  const p = 2n ** 256n - 2n ** 32n - 977n;
  const curve = makeCurve(0n, 7n, p);
  const G = {
    x: 0x79be667ef9dcbbac55a06295ce870b07029bfcdb2dce28d959f2815b16f81798n,
    y: 0x483ada7726a3c4655da4fbfc0e1108a8fd17b448a68554199c47d08ffb10d4b8n,
  };
  const k = 0xc0ffee1234567890deadbeefn;
  console.time('k*G on secp256k1');
  const Q = curve.mul(k, G);
  console.timeEnd('k*G on secp256k1');
  console.log(`Q.x = 0x${Q.x.toString(16)}`);
  console.log('Generic attack (Pollard rho) needs ~sqrt(n) ≈ 2^128 group operations.');
}
