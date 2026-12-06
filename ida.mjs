// IDA* near-optimal search for shallow (16-18 move) scrambles.
// Heuristic = max of admissible pattern-database distances, all built at startup by BFS:
//   - Kociemba phase-1 distance (sliceFlip/sliceTwist pruning tables of twophase.mjs): a lower bound on any
//     solution's length, because every solution's prefix must first reach the phase-1 subgroup.
//   - corner permutation PDB (8! = 40320), corner orientation PDB (twist, 2187), edge orientation PDB (flip, 2048)
//   - two edge-subset PDBs partitioning the 12 edges (positions + permutation of each subset)
// Deterministic: the search is limited by a fixed node budget, never by the clock.
import { BASIC, Cube } from './cube.mjs';
import { TABLES as T, COORDS as COORD, N_SLICE1 } from './twophase.mjs';

const FACT = [1, 1, 2, 6, 24, 120, 720, 5040, 40320, 362880, 3628800, 39916800, 479001600];
const CNK = Array.from({ length: 13 }, () => new Array(13).fill(0));
for (let n = 0; n <= 12; n++) for (let k = 0; k <= n; k++) CNK[n][k] = (k === 0 || k === n) ? 1 : CNK[n - 1][k - 1] + CNK[n - 1][k];

// EPMOVE[m][to] = the position whose cubie move m brings to position `to` (newEp[to] = oldEp[EPMOVE[m][to]]).
const EPMOVE = [];
for (let face = 0; face < 6; face++) {
  let cur = Array.from({ length: 12 }, (_, i) => i); // composed permutation so far, as from-index map
  for (let p = 0; p < 3; p++) {
    const nxt = new Int8Array(12);
    for (let to = 0; to < 12; to++) nxt[to] = cur[BASIC[face].ep[to]];
    EPMOVE.push(nxt);
    cur = Array.from(nxt);
  }
}

// Moves allowed after a move of face `last` (6 = start): no face twice running, opposite faces only in the
// order U D, R L, F B. Every shortest solution has an equivalent sequence obeying this (opposite turns commute,
// equal neighbours merge), so the restriction costs no optimality.
const ALLOWED = Array.from({ length: 7 }, (_, last) => {
  const out = [];
  for (let face = 0; face < 6; face++) if (last === 6 || (face !== last && face !== last - 3)) for (let p = 0; p < 3; p++) out.push(face * 3 + p);
  return Int8Array.from(out);
});

// ------------------------------------------------ corner permutation coordinate
export function cpIndex(cp) {
  let idx = 0;
  for (let i = 0; i < 7; i++) {
    let c = 0;
    const v = cp[i];
    for (let j = i + 1; j < 8; j++) if (cp[j] < v) c++;
    idx = idx * (8 - i) + c;
  }
  return idx;
}
function cpSet(idx) {
  const cp = new Array(8);
  const avail = [0, 1, 2, 3, 4, 5, 6, 7];
  for (let i = 0; i < 7; i++) {
    const f = FACT[7 - i];
    const c = (idx / f) | 0;
    idx -= c * f;
    cp[i] = avail.splice(c, 1)[0];
  }
  cp[7] = avail[0];
  return cp;
}
function buildCpMoveTable() {
  const table = new Int32Array(40320 * 18);
  const cube = new Cube();
  for (let i = 0; i < 40320; i++) {
    cube.cp = cpSet(i);
    cube.co = [0, 0, 0, 0, 0, 0, 0, 0];
    for (let j = 0; j < 6; j++) {
      for (let k = 0; k < 3; k++) {
        cube.cornerMultiply(BASIC[j]);
        table[i * 18 + j * 3 + k] = cpIndex(cube.cp);
      }
      cube.cornerMultiply(BASIC[j]);
    }
  }
  return table;
}
function bfsPDB(size, next, start = 0) {
  const dist = new Uint8Array(size).fill(255);
  dist[start] = 0;
  const queue = new Int32Array(size);
  let qh = 0, qt = 0;
  queue[qt++] = start;
  while (qh < qt) {
    const cur = queue[qh++];
    const d = dist[cur] + 1;
    for (let m = 0; m < 18; m++) {
      const ni = next(cur, m);
      if (dist[ni] === 255) { dist[ni] = d; queue[qt++] = ni; }
    }
  }
  return dist;
}

// ------------------------------------------------ edge subset coordinate
export function makeSubset(cubies) {
  const S = [...cubies].sort((a, b) => a - b);
  const k = S.length;
  const inS = new Array(12).fill(false);
  const rank = new Array(12).fill(-1);
  S.forEach((c, i) => { inS[c] = true; rank[c] = i; });
  const size = CNK[12][k] * FACT[k];
  function get(ep, off) {
    let comb = 0, perm = 0, cnt = 0;
    const seq = makeSubset._seq;
    for (let pos = 0; pos < 12; pos++) {
      const c = ep[off + pos];
      if (inS[c]) { comb += CNK[pos][cnt + 1]; seq[cnt++] = rank[c]; }
    }
    for (let i = 0; i < k - 1; i++) {
      let c = 0;
      const v = seq[i];
      for (let j = i + 1; j < k; j++) if (seq[j] < v) c++;
      perm = perm * (k - i) + c;
    }
    return comb * FACT[k] + perm;
  }
  function set(idx, ep) {
    ep.fill(-1);
    let comb = (idx / FACT[k]) | 0;
    let perm = idx - comb * FACT[k];
    const pos = makeSubset._pos;
    for (let i = k - 1; i >= 0; i--) {
      let q = i;
      while (CNK[q + 1][i + 1] <= comb) q++;
      pos[i] = q;
      comb -= CNK[q][i + 1];
    }
    const avail = [...S];
    for (let i = 0; i < k; i++) {
      const f = FACT[k - 1 - i];
      const d = (perm / f) | 0;
      perm -= d * f;
      ep[pos[i]] = avail.splice(d, 1)[0];
    }
  }
  const solvedIdx = get([0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11], 0);
  return { S, k, size, get, set, solvedIdx };
}
makeSubset._seq = new Int8Array(12);
makeSubset._pos = new Int8Array(12);

function buildSubsetPDB(sub) {
  const ep = new Int8Array(12);
  const nep = new Int8Array(12);
  return bfsPDB(sub.size, (cur, m) => {
    sub.set(cur, ep);
    const P = EPMOVE[m];
    for (let to = 0; to < 12; to++) nep[to] = ep[P[to]];
    return sub.get(nep, 0);
  }, sub.solvedIdx);
}

// ------------------------------------------------ PDB bundle
export function buildPDBs(subsetsDef) {
  const cpMove = buildCpMoveTable();
  const cpPDB = bfsPDB(40320, (i, m) => cpMove[i * 18 + m]);
  const twistPDB = bfsPDB(2187, (i, m) => T.twist[i * 18 + m]);
  const flipPDB = bfsPDB(2048, (i, m) => T.flip[i * 18 + m]);
  const subs = subsetsDef.map((cubies) => {
    const sub = makeSubset(cubies);
    return { sub, pdb: buildSubsetPDB(sub) };
  });
  return { cpPDB, twistPDB, flipPDB, subs, cpMove };
}

// ------------------------------------------------ the search
const MAXD = 26;
const flipS = new Int32Array(MAXD + 1);
const twistS = new Int32Array(MAXD + 1);
const frS = new Int32Array(MAXD + 1);
const cpS = new Int32Array(MAXD + 1);
const epS = new Int8Array((MAXD + 1) * 12);
const path = new Int8Array(MAXD + 1);
const FOUND = -1, ABORT = -2;

export function idaSolve(cube, PDB, { budget = 10000000, upper = 99 } = {}) {
  const { cpPDB, twistPDB, flipPDB, subs } = PDB;
  let spent = 0;
  let found = null;

  const hAt = (depth) => {
    const flip = flipS[depth], twist = twistS[depth], fr = frS[depth];
    const slice = (fr / 24) | 0;
    let h = T.sliceFlip[flip * N_SLICE1 + slice];
    const hT = T.sliceTwist[twist * N_SLICE1 + slice];
    if (hT > h) h = hT;
    const hC = cpPDB[cpS[depth]];
    if (hC > h) h = hC;
    const hTw = twistPDB[twist];
    if (hTw > h) h = hTw;
    const hF = flipPDB[flip];
    if (hF > h) h = hF;
    for (let s = 0; s < subs.length; s++) {
      const d = subs[s].pdb[subs[s].sub.get(epS, depth * 12)];
      if (d > h) h = d;
    }
    return h;
  };
  const solvedAt = (depth) => {
    if (flipS[depth] !== 0 || twistS[depth] !== 0 || cpS[depth] !== 0) return false;
    const off = depth * 12;
    for (let i = 0; i < 12; i++) if (epS[off + i] !== i) return false;
    return subs.every(({ sub }) => sub.get(epS, off) === sub.solvedIdx);
  };

  function dfs(depth, bound, lastFace) {
    if (++spent > budget) return ABORT;
    const f = depth + hAt(depth);
    if (f > bound) return f;
    if (solvedAt(depth)) { found = Array.from(path.subarray(0, depth)); return FOUND; }
    let minNext = Infinity;
    const moves = ALLOWED[lastFace];
    const flip = flipS[depth], twist = twistS[depth], fr = frS[depth], cp = cpS[depth];
    const epOff = depth * 12, nepOff = epOff + 12;
    for (let i = 0; i < moves.length; i++) {
      const m = moves[i];
      flipS[depth + 1] = T.flip[flip * 18 + m];
      twistS[depth + 1] = T.twist[twist * 18 + m];
      frS[depth + 1] = T.FRtoBR[fr * 18 + m];
      cpS[depth + 1] = PDB.cpMove[cp * 18 + m];
      const P = EPMOVE[m];
      for (let to = 0; to < 12; to++) epS[nepOff + to] = epS[epOff + P[to]];
      path[depth] = m;
      const t = dfs(depth + 1, bound, (m / 3) | 0);
      if (t === FOUND || t === ABORT) return t;
      if (t < minNext) minNext = t;
    }
    return minNext;
  }

  flipS[0] = COORD.flip.get(cube);
  twistS[0] = COORD.twist.get(cube);
  frS[0] = COORD.FRtoBR.get(cube);
  cpS[0] = cpIndex(cube.cp);
  epS.set(cube.ep, 0);
  const h0 = hAt(0);
  if (solvedAt(0)) return { moves: [], nodes: 0, proven: true };

  let best = null;
  let limit = upper - 1;
  while (spent <= budget) {
    let bound = h0;
    let aborted = false;
    while (bound <= limit) {
      found = null;
      const t = dfs(0, bound, 6);
      if (t === ABORT) { aborted = true; break; }
      if (t === FOUND) { best = found; limit = best.length - 1; break; }
      bound = t;
    }
    if (aborted) break;
    if (bound > limit && best === null) break;      // no solution under upper at all
    if (bound > limit && best !== null) return { moves: best, nodes: spent, proven: true };
    if (best === null) break;
    // otherwise a shorter solution was found; loop to try to beat it while budget remains
  }
  return { moves: best, nodes: spent, proven: false };
}
