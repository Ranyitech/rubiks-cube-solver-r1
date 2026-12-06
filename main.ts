// rubiks-cube-solver-01 entry: solve every cube of the set as shortly as we can.
//
// Pipeline per cube (all budgets are fixed node counts, never the clock, so two runs are byte-identical):
//   1. Two-phase round 1: Kociemba two-phase anytime search (twophase.mjs, adapted from the kit's house
//      baseline, cubejs 1.3.2, MIT - see LICENSE and the headers of cube.mjs / twophase.mjs) run in six
//      views of the cube: three whole-cube orientations (the U/D, R/L and F/B axes made vertical, via
//      rot.mjs conjugation) times the cube and its inverse. Different views decompose differently, and
//      the shortest solution wins. Round 1 already guarantees a solution of at most 22 moves.
//   2. Two-phase round 2: the same six views with a larger node budget, capped at one move under the
//      best length so far, which focuses the search on strictly shorter solutions.
//   3. IDA* window polish (ida.mjs + window.mjs): an exact IDA* search with pattern-database heuristics
//      (phase-1 pruning distance, corner-permutation / corner-orientation / edge-orientation PDBs, all
//      built at startup) tries to replace windows of 5..12 moves of the incumbent solution by shorter
//      equivalent sequences, splicing any improvement in.
//   Fallback: if anything above failed to produce a solution (it should not), a plain first-solution
//   two-phase run at maxLength 25; and any unexpected error on one cube degrades to an empty answer
//   for that cube only, never to a crashed run.
//
// The full-cube IDA* of ida.mjs is also correct on its own (it proves optimal solutions for cubes up to
// about 12 moves in calibration), but at the competition's 16-18 move depths its heuristic gap makes it
// far slower than the two-phase views, so it is used where it is strong: short window subproblems.
import { mkdirSync, readdirSync, readFileSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { Cube, moveName } from './cube.mjs';
import { initTables, solve } from './twophase.mjs';
import { buildPDBs, idaSolve } from './ida.mjs';
import { cubeInverse, windowOptimize } from './window.mjs';
import { makeView } from './rot.mjs';

const I = process.env.MAKEFUN_INPUT_DIR ?? '/input';
const O = process.env.MAKEFUN_OUTPUT_DIR ?? '/output';

// Node budgets (deterministic work budgets; measured on the practice set to keep the whole set
// comfortably inside the 60 s wall on one core - see the calibration report).
const R1_NODES = 2500000;   // per view, round 1
const R2_NODES = 4000000;   // per view, round 2
const WIN_NODES = 300000;   // per cube, IDA* window polish total
const WIN_PER = 100000;     // per window

const VIEWS = [
  makeView((v) => v),
  makeView(([x, y, z]) => [-y, x, z]),
  makeView(([x, y, z]) => [x, -z, y]),
];
const invertSeq = (S) => S.slice().reverse().map((m) => {
  const f = (m / 3) | 0, p = m % 3;
  return f * 3 + (p === 1 ? 1 : 2 - p);
});

function solveInView(cube, view, budget, maxLength) {
  const turned = Cube.fromFacelets(view.transform(cube.toFacelets(), view.rho));
  if (turned === null) return null;
  const r = solve(turned, { maxLength, nodes: budget });
  if (!r.moves) return null;
  return r.moves.map((m) => view.rhoInv[(m / 3) | 0] * 3 + (m % 3));
}

function viewRound(cube, best, budget) {
  const maxLength = best ? best.length - 1 : 22;
  if (maxLength < 13) return best;
  for (const view of VIEWS) {
    for (const inv of [false, true]) {
      let sol = solveInView(inv ? cubeInverse(cube) : cube, view, budget, maxLength);
      if (sol && inv) sol = invertSeq(sol);
      if (sol && (!best || sol.length < best.length)) best = sol;
    }
  }
  return best;
}

function solveCube(cube, PDB) {
  if (cube.isSolved()) return [];
  let best = viewRound(cube, null, R1_NODES);
  if (best && best.length > 14) best = viewRound(cube, best, R2_NODES);
  if (!best) {
    const r = solve(cube, { maxLength: 25, first: true, nodes: 20000000 });
    best = r.moves ?? [];
  }
  if (best.length > 6) {
    const r = windowOptimize(cube, best, PDB, { totalBudget: WIN_NODES, windowBudget: WIN_PER, maxWin: 12, minWin: 5 });
    if (r.moves && r.moves.length < best.length) best = r.moves;
  }
  return best;
}

initTables();
const PDB = buildPDBs([]);
for (const id of readdirSync(I).sort()) {
  let moves = [];
  try {
    const cube = Cube.fromFacelets(readFileSync(join(I, id, 'cube.txt'), 'utf8').trim());
    if (cube !== null) moves = solveCube(cube, PDB);
  } catch {
    moves = [];
  }
  mkdirSync(join(O, id), { recursive: true });
  writeFileSync(join(O, id, 'solution.txt'), moves.map(moveName).join(' ') + '\n');
}
