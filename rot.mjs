// Whole-cube rotation views via facelet position permutation + colour relabelling (conjugation).
// Facelet (position, normal) in 3D: x=R, y=U, z=F. Faces in string order U,R,F,D,L,B (9 each).
const FACES = "URFDLB";
function faceletPN() {
  const out = [];
  for (let f = 0; f < 6; f++) for (let r = 0; r < 3; r++) for (let c = 0; c < 3; c++) {
    let p, n;
    if (f === 0) { p = [c - 1, 1, r - 1]; n = [0, 1, 0]; }        // U
    else if (f === 1) { p = [1, 1 - r, 1 - c]; n = [1, 0, 0]; }   // R
    else if (f === 2) { p = [c - 1, 1 - r, 1]; n = [0, 0, 1]; }   // F
    else if (f === 3) { p = [c - 1, -1, 1 - r]; n = [0, -1, 0]; } // D
    else if (f === 4) { p = [-1, 1 - r, c - 1]; n = [-1, 0, 0]; } // L
    else { p = [1 - c, 1 - r, -1]; n = [0, 0, -1]; }              // B
    out.push({ p, n });
  }
  return out;
}
const PN = faceletPN();
const keyOf = (p, n) => p.join(",") + "|" + n.join(",");
const INDEX = new Map(PN.map((x, i) => [keyOf(x.p, x.n), i]));
const NORMAL_FACE = new Map([["0,1,0", 0], ["1,0,0", 1], ["0,0,1", 2], ["0,-1,0", 3], ["-1,0,0", 4], ["0,0,-1", 5]]);

/** Build a view: rotate positions by R (a function on [x,y,z]); relabel colours by the centre permutation. */
export function makeView(R) {
  // perm[i] = index the sticker at i moves to
  const perm = new Array(54);
  // rho[f] = face that face f's centre moves to
  const rho = new Array(6);
  for (let i = 0; i < 54; i++) {
    const { p, n } = PN[i];
    perm[i] = INDEX.get(keyOf(R(p), R(n)));
    if (i % 9 === 4) rho[(i / 9) | 0] = NORMAL_FACE.get(R(n).join(","));
  }
  const rhoInv = new Array(6);
  rho.forEach((v, i) => { rhoInv[v] = i; });
  // transformed string: sticker at i moves to perm[i]; its colour letter is relabelled by rhoInv
  // (the centre that lands on face f came from face rhoInv[f], so colour of face g becomes rho(g)... we test both)
  function transform(s, relabel) {
    const out = new Array(54);
    for (let i = 0; i < 54; i++) out[perm[i]] = FACES[relabel[FACES.indexOf(s[i])]];
    return out.join("");
  }
  return { perm, rho, rhoInv, transform };
}
