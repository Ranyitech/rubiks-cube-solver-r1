// Window optimisation: replace a contiguous window S[i..j) of a solution by a shorter equivalent sequence,
// found by IDA* on the windows difference cube. Deterministic (fixed node budgets, fixed scan order).
import { Cube } from "./cube.mjs";
import { idaSolve } from "./ida.mjs";

export function cubeInverse(X) {
  const inv = new Cube();
  for (let i = 0; i < 8; i++) { inv.cp[X.cp[i]] = i; inv.co[X.cp[i]] = (3 - X.co[i]) % 3; }
  for (let i = 0; i < 12; i++) { inv.ep[X.ep[i]] = i; inv.eo[X.ep[i]] = X.eo[i]; }
  return inv;
}
export function cubeMultiply(A, B) { // A followed by B (same composition as applying Bs moves to A)
  const C = A.clone();
  C.cornerMultiply(B).edgeMultiply(B);
  return C;
}

/** Try to shorten solution S (move numbers) of cube C. Returns {moves, nodes}. */
export function windowOptimize(C, S, PDB, { totalBudget = 4000000, windowBudget = 250000, maxWin = 12, minWin = 5 } = {}) {
  let best = S.slice();
  let spent = 0;
  let improved = true;
  let passes = 0;
  while (improved && spent < totalBudget && passes < 6) {
    improved = false;
    passes++;
    // prefix states
    const P = [C.clone()];
    for (let i = 0; i < best.length; i++) P.push(P[i].clone().turn(best[i]));
    outer:
    for (let w = Math.min(maxWin, best.length); w >= minWin; w--) {
      for (let i = 0; i + w <= best.length; i++) {
        if (spent >= totalBudget) break outer;
        const D = cubeMultiply(cubeInverse(P[i]), P[i + w]);
        const target = cubeInverse(D); // the cube IDA* must solve; its solution is the replacement window
        const r = idaSolve(target, PDB, { budget: Math.min(windowBudget, totalBudget - spent), upper: w });
        spent += r.nodes;
        if (r.moves && r.moves.length < w) {
          best = [...best.slice(0, i), ...r.moves, ...best.slice(i + w)];
          improved = true;
          break outer; // restart with fresh prefixes
        }
      }
    }
  }
  return { moves: best, nodes: spent };
}
