import test from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { generate, validate, serialize, analyze, renameReferences, autoSymbol, assumptionList, impliedAssumptions } from '../src/lib/generator.js';
import { LIBRARY, BY_ID } from '../src/lib/library.js';

const root = path.join(path.dirname(fileURLToPath(import.meta.url)), '..');
const clone = (o) => JSON.parse(JSON.stringify(o));
// Deep copy with every object's keys in reverse order.
const reverseKeys = (o) => (Array.isArray(o) ? o.map(reverseKeys)
  : o && typeof o === 'object' ? Object.fromEntries(Object.entries(o).reverse().map(([k, v]) => [k, reverseKeys(v)])) : o);

test('every library model is valid and matches its golden R file (run `npm run examples` to update)', () => {
  for (const m of LIBRARY) {
    const res = generate(m);
    assert.ok(res.ok, `${m.id}: ${res.errors.map((e) => e.message).join('; ')}`);
    const golden = fs.readFileSync(path.join(root, 'examples', m.id + '.R'), 'utf8');
    assert.equal(res.code, golden, `${m.id}.R is out of date`);
  }
});

test('generation is deterministic: repeated runs, JSON round-trip and key order do not matter', () => {
  for (const m of LIBRARY) {
    const a = generate(m).code;
    assert.equal(generate(m).code, a);
    assert.equal(generate(JSON.parse(serialize(m))).code, a);
    assert.equal(generate(reverseKeys(m)).code, a, m.id);
  }
});

test('diagram layout does not affect the code', () => {
  const m = clone(BY_ID.seir);
  const before = generate(m).code;
  m.compartments.forEach((c) => { c.x += 123; c.y -= 45; });
  m.flows.forEach((f) => { f.curve = 77; });
  assert.equal(generate(m).code, before);
});

test('flows become correctly signed terms (per-capita x source, absolute as-is)', () => {
  const code = generate(BY_ID.seir_vital).code;
  assert.match(code, /dS <- mu \* N - lam \* S - mu \* S\n/);
  assert.match(code, /dE <- lam \* S - sigma \* E - mu \* E\n/);
  assert.match(code, /list\(c\(dS, dE, dI, dR\), c\(incidence = incidence\)\)/);
  const seachr = generate(BY_ID.seachr).code;
  assert.match(seachr, /dA <- nu \* \(1 - gamma\) \* E - tauA \* A \+ nu \* \(1 - gamma \/ 2\) \* ER\n/);
  assert.match(seachr, /dD <- tauH \* omega \* H\n/);
});

test('rates with low-precedence operators are parenthesised', () => {
  const m = clone(BY_ID.sir);
  m.flows[1].rate = 'gamma + 0.01';
  assert.match(generate(m).code, /dI <- lam \* S - \(gamma \+ 0\.01\) \* I/);
  m.flows[1].rate = 'gamma * (1 - 0.1)';
  assert.match(generate(m).code, /dI <- lam \* S - gamma \* \(1 - 0\.1\) \* I/);
});

test('variables are emitted in dependency order', () => {
  const m = clone(BY_ID.seir_vital);
  m.variables.reverse(); // lam listed before beta
  const code = generate(m).code;
  assert.ok(code.indexOf('beta <- ') < code.indexOf('lam <- '));
});

test('initial values may depend on parameters and each other', () => {
  const m = clone(BY_ID.sir);
  m.parameters.push({ name: 'N0', value: '1000', description: '' });
  m.compartments[0].init = 'N0 - I';
  const code = generate(m).code;
  assert.match(code, /state <- with\(as\.list\(parameters\), \{\n {2}I <- 10[^\n]*\n {2}S <- N0 - I[^\n]*\n {2}R <- 0/);
});

function errorsOf(m) { return validate(m).errors.map((e) => e.message); }

test('validation: unknown names, bad syntax, reserved names, duplicates', () => {
  let m = clone(BY_ID.sir);
  m.variables[0].expr = 'betta * I / N';
  assert.ok(validate(m).errors.some((e) => e.unknown === 'betta'));

  m = clone(BY_ID.sir);
  m.flows[0].rate = 'beta * (I';
  assert.match(errorsOf(m).join(), /Unclosed/);

  m = clone(BY_ID.sir);
  m.compartments[2].name = 'F';
  assert.match(errorsOf(m).join(), /reserved/);

  m = clone(BY_ID.sir);
  m.parameters[1].name = 'beta';
  assert.match(errorsOf(m).join(), /already used/);

  m = clone(BY_ID.sir);
  m.parameters[0].value = 'gamma * 3';
  assert.match(errorsOf(m).join(), /unknown name "gamma"|cannot be used/);

  m = clone(BY_ID.sir);
  m.variables[0].expr = 'foo(I)';
  assert.match(errorsOf(m).join(), /not supported/);
});

test('validation: per-capita inflow, self-loops and cycles', () => {
  let m = clone(BY_ID.sir);
  m.flows.push({ id: 'fx', from: null, to: 'c1', kind: 'per_capita', rate: 'beta', output: '', curve: 0 });
  assert.match(errorsOf(m).join(), /per-capita rate needs a source/);

  m = clone(BY_ID.sir);
  m.flows[0].to = m.flows[0].from;
  assert.match(errorsOf(m).join(), /same/);

  m = clone(BY_ID.sir);
  m.variables.push({ name: 'a', expr: 'b', description: '' }, { name: 'b', expr: 'a', description: '' });
  assert.match(errorsOf(m).join(), /cycle/);
  assert.equal(generate(m).code, null);
});

test('renameReferences rewrites whole identifiers only', () => {
  const m = clone(BY_ID.sir);
  m.variables[0].expr = 'beta * I / N + beta2';
  renameReferences(m, 'beta', 'b');
  assert.equal(m.variables[0].expr, 'b * I / N + beta2');
});

test('expression analysis and display symbols', () => {
  assert.equal(analyze('nu*(1-gamma)').code, 'nu * (1 - gamma)');
  assert.equal(analyze('-a^2').lowPrecedence, true);
  assert.equal(analyze('a/b*c').lowPrecedence, false);
  assert.equal(analyze('(t>=t0)*c0').code, '(t >= t0) * c0');
  assert.equal(autoSymbol('gamma'), 'γ');
  assert.equal(autoSymbol('tau_A'), 'τ_A');
  assert.equal(autoSymbol('muo'), 'μ_o');
  assert.equal(autoSymbol('R0'), 'R_0');
  assert.equal(autoSymbol('lam'), 'λ');
});

test('the plot gallery covers every library model with its current values (run `npm run gallery` to update)', () => {
  const gallery = JSON.parse(fs.readFileSync(path.join(root, 'src', 'data', 'gallery.json'), 'utf8'));
  assert.deepEqual(Object.keys(gallery.models).sort(), LIBRARY.map((m) => m.id).sort());
  for (const m of LIBRARY) {
    const g = gallery.models[m.id];
    assert.ok(g.plots.length >= 1, `${m.id}: no plots`);
    g.plots.forEach((f) => assert.ok(fs.existsSync(path.join(root, 'public', 'gallery', f)), `${m.id}: missing ${f}`));
    assert.deepEqual(Object.keys(g.param), m.parameters.map((p) => p.name), `${m.id}: parameters changed`);
    assert.deepEqual(Object.keys(g.init), m.compartments.map((c) => c.name), `${m.id}: compartments changed`);
    m.parameters.forEach((p) => {
      if (!Number.isNaN(Number(p.value))) assert.equal(g.param[p.name], Number(p.value), `${m.id}: ${p.name} changed`);
    });
  }
});

test('assumptions: every library model states some, and they are written into the R header', () => {
  for (const m of LIBRARY) {
    const list = assumptionList(m);
    assert.ok(list.length > 0, `${m.id} has no assumptions`);
    const header = generate(m).code.split('library(deSolve)')[0];
    assert.match(header, /## Assumptions:\n/, m.id);
    assert.match(header, /## Implied by the equations:\n/, m.id);
  }
  const code = generate(BY_ID.typhoid_pitzer2014).code;
  assert.match(code, /##   - \[simplification\] Drops the age structure/);
});

test('assumptions: cleaned on save, empty ones dropped, and they do not affect the equations', () => {
  const m = clone(BY_ID.sir);
  m.assumptions = ['  plain string  ', { text: '', type: 'model' }, { text: 'Changed from the source', type: 'simplification' }, { text: 'x', type: 'bogus' }];
  assert.deepEqual(JSON.parse(serialize(m)).assumptions, [
    { text: 'plain string', type: 'model' },
    { text: 'Changed from the source', type: 'simplification' },
    { text: 'x', type: 'model' },
  ]);
  const body = (mm) => generate(mm).code.split('library(deSolve)')[1];
  assert.equal(body(m), body(BY_ID.sir));
  delete m.assumptions;
  assert.equal(JSON.parse(serialize(m)).assumptions, undefined);
  assert.doesNotMatch(generate(m).code, /## Assumptions:/);
});

test('implied assumptions follow the structure of the equations', () => {
  const keys = (id) => impliedAssumptions(BY_ID[id]).map((a) => a.key);
  assert.deepEqual(keys('sir'), ['deterministic', 'homogeneous', 'memoryless', 'closed', 'constant_rates', 'frequency_dependent']);
  assert.ok(!keys('seir_vital').includes('closed'), 'births and deaths: not closed');
  assert.ok(keys('ebola_chowell_2004').includes('no_births'), 'disease deaths only');
  assert.ok(keys('seir_lockdown').includes('time_varying'));
  assert.ok(keys('rabies_density').includes('density_dependent'));
  assert.ok(!keys('rabies_density').includes('frequency_dependent'));
  // A population total defined as a variable scales the rate; its compartments are not drivers.
  const ebola = impliedAssumptions(BY_ID.ebola_chowell_2004).find((a) => a.key === 'frequency_dependent');
  assert.match(ebola.text, /S → E \(driven by I\)/);
  // Hosts with no births or deaths are closed even when their vectors are not.
  const rm = impliedAssumptions(BY_ID.ross_macdonald).find((a) => a.key === 'closed');
  assert.match(rm.text, /Sh, Ih/);
  // Death flows to outside are not transmission, even when their rate uses other compartments.
  assert.doesNotMatch(impliedAssumptions(BY_ID.sir_two_age).map((a) => a.text).join(' '), /→ \(outside\)/);
});

test('every compartment in a population with births also has deaths (catches flows dropped on import)', () => {
  // Compartments that leave only by ageing (children in age-structured models) or through a death counter.
  const EXEMPT = { sir_two_age: ['Sc', 'Ic', 'Rc'], rubella_crs: ['Sch', 'Ich', 'Rch'], rabies_dog_human_vaccination: ['Id'], covid_kucharski2020: ['Qr'] };
  for (const m of LIBRARY) {
    const group = {};
    m.compartments.forEach((c) => { group[c.id] = c.id; });
    const root = (x) => { while (group[x] !== x) x = group[x]; return x; };
    m.flows.forEach((f) => { if (f.from && f.to) group[root(f.from)] = root(f.to); });
    const born = new Set(m.flows.filter((f) => !f.from && f.to).map((f) => root(f.to)));
    const dies = new Set(m.flows.filter((f) => f.from && !f.to).map((f) => f.from));
    const leaves = new Set(m.flows.filter((f) => f.from).map((f) => f.from));
    const missing = m.compartments.filter((c) => born.has(root(c.id)) && leaves.has(c.id) && !dies.has(c.id)
      && !(EXEMPT[m.id] || []).includes(c.name));
    // Absorbing compartments (no outflow at all) that are counted as living must also die.
    const stuck = m.compartments.filter((c) => born.has(root(c.id)) && !leaves.has(c.id) && c.inN !== false
      && !(EXEMPT[m.id] || []).includes(c.name));
    assert.deepEqual([...missing, ...stuck].map((c) => c.name), [], `${m.id}: compartments with no deaths`);
  }
});
