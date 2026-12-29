// Exercise the same parser and tests used by the dedicated browser worker.
const fs = require('node:fs');
const path = require('node:path');
const assert = require('node:assert/strict');
const worker = require('../HiMOHub_step323/public/workcalc47.js');
const read = name => fs.readFileSync(path.join(__dirname, name), 'utf8');

const values = worker.parse(read('protein.tsv'), 'protein');
const groups = worker.groups(read('protein-groups.tsv'), values.samples);
const design = worker.design(groups, 'Group A', 'Group B');
assert.deepEqual([design.n1, design.n2, design.paired], [4, 4, false]);
const rows = worker.tests(values.genes, values.mat, design);
assert.equal(rows.length, 12);
assert.equal(rows[0].feature, 'Marker_01');
assert.ok(Math.abs(rows[0].effect + 1.975) < 1e-12);
assert.ok(Math.abs(rows[0].q - 0.00017155719658) < 1e-10);
assert.equal(rows.filter(row => row.q < 0.05).length, 5);
