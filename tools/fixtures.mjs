// Erzeugt die Testeingaben in tests/fixtures/ aus den gebauten Paketen von `baustatik`.
//
//   node tools/fixtures.mjs [--elements 300] [--out tests/fixtures]
//
// `baustatik` wird nur gelesen; sein Ort lässt sich über die Umgebungsvariable
// BAUSTATIK setzen (Vorgabe: Nachbarordner). Die Rust-Tests brauchen danach weder
// Node noch `baustatik`.
//
// Eine Datei enthält Fasern, Gesetze und Dehnungsgrenzen. Stäbe und Schnittgrößen
// stehen im Test. „Unbegrenzt“ steht als Text "inf", weil JSON kein Infinity kennt.

import { mkdir, writeFile } from 'node:fs/promises';
import { register } from 'node:module';
import { join, resolve } from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';
import { parseArgs } from 'node:util';

const HERE = fileURLToPath(new URL('.', import.meta.url));
const BAUSTATIK = resolve(process.env.BAUSTATIK ?? join(HERE, '../../baustatik'));
const url = (path) => pathToFileURL(join(BAUSTATIK, path)).href;
const load = (name) => import(url(`packages/${name}/dist/index.js`));

// `mesh-2d-wasm` ist mit endungslosen Importen gebaut.
register(url('verifaction/extensionless-hook.mjs'));

const { DEFAULT_SECTION_POLICY } = await load('cross-section');
const { computeFESectionValues } = await load('cross-section-fe');
const { fibreCloud, reinforcementChannel, resolveReferencePoint } = await load('section-fibre');
const { law, packBeamRun, packLaws, resolveDesignCode, sectionConfig } = {
  ...(await load('concrete-design')),
};

const { values: cli } = parseArgs({
  options: {
    elements: { type: 'string', default: '300' },
    out: { type: 'string', default: join(HERE, '../tests/fixtures') },
  },
});

// ---------------------------------------------------------------------------
// Querschnitte [mm], z nach unten ab Oberkante
// ---------------------------------------------------------------------------

const rectangle = (b, h) => [ring([-b / 2, 0], [b / 2, 0], [b / 2, h], [-b / 2, h])];

const tee = (bf, hf, bw, h) => [
  ring(
    [-bf / 2, 0], [bf / 2, 0], [bf / 2, hf], [bw / 2, hf],
    [bw / 2, h], [-bw / 2, h], [-bw / 2, hf], [-bf / 2, hf],
  ),
];

const angle = (b, h, t) => [ring([0, 0], [b, 0], [b, t], [t, t], [t, h], [0, h])];

const box = (b, h, t) => [
  ring([-b / 2, 0], [b / 2, 0], [b / 2, h], [-b / 2, h]),
  ring([-b / 2 + t, t], [-b / 2 + t, h - t], [b / 2 - t, h - t], [b / 2 - t, t]),
];

function ring(...points) {
  return { vertices: points.map(([y, z]) => ({ y, z })) };
}

const SECTIONS = {
  'platte-1000x200-c25': { rings: rectangle(1000, 200), concrete: 'C25/30' },
  'rechteck-250x400-c20': { rings: rectangle(250, 400), concrete: 'C20/25' },
  'plattenbalken-2580x650-c20': { rings: tee(2580, 180, 300, 650), concrete: 'C20/25' },
  'rechteck-300x500-c30': { rings: rectangle(300, 500), concrete: 'C30/37' },
  'rechteck-300x500-c30-ohne-verfestigung': {
    rings: rectangle(300, 500), concrete: 'C30/37', hardening: false,
  },
  'rechteck-400x500-c35': { rings: rectangle(400, 500), concrete: 'C35/45' },
  'plattenbalken-2400x720-c35-ohne-verfestigung': {
    rings: tee(2400, 120, 260, 720), concrete: 'C35/45', hardening: false,
  },
  'rechteck-400x450-c30': { rings: rectangle(400, 450), concrete: 'C30/37' },
  'rechteck-300x500-c55': { rings: rectangle(300, 500), concrete: 'C55/67' },
  'rechteck-300x500-c90': { rings: rectangle(300, 500), concrete: 'C90/105' },
  'winkel-400x600x150-c30': { rings: angle(400, 600, 150), concrete: 'C30/37' },
  'hohlkasten-600x800x120-c30': { rings: box(600, 800, 120), concrete: 'C30/37' },
};

// ---------------------------------------------------------------------------
// Arbeitslinien
// ---------------------------------------------------------------------------

/** Exponent n der Betonlinie nach DIN EN 1992-1-1, Tabelle 3.1. */
function exponent(fck) {
  return fck <= 50 ? 2 : 1.4 + 23.4 * ((90 - fck) / 100) ** 4;
}

/**
 * Parabel-Rechteck für n < 2 aus zwei kubischen Abschnitten, die Wert und
 * Steigung an den Enden treffen. `baustatik` rechnet immer mit n = 2, das liegt
 * ab C55/67 auf der unsicheren Seite.
 */
function highStrengthLaw(fcd, epsC2, epsCu2, n) {
  const sigma = (x) => -fcd * (1 - (1 - x) ** n); // x = |ε|/εc2
  const slope = (x) => -fcd * n * (1 - x) ** (n - 1);
  // Hermite-Kubik in x auf [a, b], entwickelt um x = 0.
  const cubic = (a, b) => {
    const h = b - a;
    const [p, q, dp, dq] = [sigma(a), sigma(b), slope(a) * h, slope(b) * h];
    const u = [p, dp, 3 * (q - p) - 2 * dp - dq, 2 * (p - q) + dp + dq];
    const [k1, k2, k3] = [u[1] / h, u[2] / h ** 2, u[3] / h ** 3];
    return [u[0] - k1 * a + k2 * a ** 2 - k3 * a ** 3, k1 - 2 * k2 * a + 3 * k3 * a ** 2, k2 - 3 * k3 * a, k3];
  };
  const at = (c, x) => c[0] + x * (c[1] + x * (c[2] + x * c[3]));
  const error = (m) => {
    const [lower, upper] = [cubic(0, m), cubic(m, 1)];
    let worst = 0;
    for (let x = 0; x <= 1; x += 1 / 512) {
      worst = Math.max(worst, Math.abs(at(x < m ? lower : upper, x) - sigma(x)));
    }
    return worst / fcd;
  };
  const candidates = Array.from({ length: 90 }, (_, i) => 0.1 + i / 100);
  const m = candidates.reduce((best, c) => (error(c) < error(best) ? c : best));
  if (error(m) > 5e-3) throw new Error(`Betonlinie: Fehler ${error(m)} · fcd`);
  // x = −ε/εc2
  const inStrain = (c) => c.map((k, power) => k / (-epsC2) ** power);
  return law(
    `Parabel-Rechteck, n = ${n.toFixed(3)}`,
    [
      { epsBreak: -epsC2, c: [-fcd, 0, 0, 0] },
      { epsBreak: -m * epsC2, c: inStrain(cubic(m, 1)) },
      { epsBreak: 0, c: inStrain(cubic(0, m)) },
      { epsBreak: Number.POSITIVE_INFINITY, c: [0, 0, 0, 0] },
    ],
    -epsCu2,
    Number.POSITIVE_INFINITY,
  );
}

// ---------------------------------------------------------------------------
// Erzeugen und Schreiben
// ---------------------------------------------------------------------------

async function kernelInput({ rings, concrete, hardening = true }) {
  const policy = { ...DEFAULT_SECTION_POLICY, FEElements: Number(cli.elements) };
  const fe = await computeFESectionValues({ kind: 'outline', rings, outline: [] }, policy, {});
  if (fe.kind !== 'solved') throw new Error(`Netz verweigert: ${JSON.stringify(fe)}`);
  const cloud = fibreCloud(fe.mesh, 6);

  const code = resolveDesignCode('EC2:2004/DE:2013-04');
  const norm = code.designValues({
    concreteGrade: concrete, reinforcementGrade: 'B500B', situation: 'persistent',
  });
  const values = hardening ? norm : { ...norm, ftd: norm.fyd };
  const config = sectionConfig(
    {
      cloud,
      bars: reinforcementChannel([]),
      refPoint: resolveReferencePoint(cloud, { kind: 'centroid' }),
      cuts: [],
      outline: [],
    },
    code,
    values,
    { trussGeometry: { bw: 1, z: 1, Ac: 1 } },
  );

  const n = exponent(values.concrete.fck);
  const laws = n === 2
    ? config.laws
    : packLaws([highStrengthLaw(values.fcd, values.epsC2, values.epsCu2, n), code.laws(values)[1]]);
  return packBeamRun({ ...config, laws }, []);
}

function document({ count, scalars, buffers }) {
  const text = (v) => {
    if (Number.isFinite(v)) return Number(v.toPrecision(15));
    if (v === Number.POSITIVE_INFINITY) return 'inf';
    if (v === Number.NEGATIVE_INFINITY) return '-inf';
    throw new Error(`nicht darstellbar: ${v}`);
  };
  const list = (group, f) =>
    Object.entries(group).map(([k, v]) => `    ${JSON.stringify(k)}: ${JSON.stringify(f(v))}`).join(',\n');
  return `{
  "count": ${count},
  "scalars": {\n${list(scalars, text)}\n  },
  "buffers": {\n${list(buffers, (b) => Array.from(b, text))}\n  }
}\n`;
}

await mkdir(cli.out, { recursive: true });
for (const [name, section] of Object.entries(SECTIONS)) {
  const input = await kernelInput(section);
  await writeFile(join(cli.out, `${name}.json`), document(input));
  console.log(`${name}: ${input.buffers.fibers_y.length} Fasern`);
}

// Ein vollständiger Eingabesatz der bestehenden Kette, mit Querkraft und Torsion.
const demo = await import(url('apps/demo/cross-section/interface.mjs'));
const log = console.log;
console.log = () => {};
const { kernelInput: full } = await demo.runInterfacePipeline();
console.log = log;
await writeFile(join(cli.out, 'balken-300x500-vollstaendig.json'), document(full));
console.log('balken-300x500-vollstaendig');
