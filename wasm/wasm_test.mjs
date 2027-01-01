// Test of the WebAssembly modules in dist/ (see Makefile):
//
//   node wasm_test.mjs             all tests
//   node wasm_test.mjs NAME ...    only the records of ../test/NAME_input
//
// 1. Each record of the files ../test/*_input is calculated by runText() and
//    by ../src/primer3_core; both must give the same tags in the same order.
// 2. run() and what primer3_core does not have: types, libraries as lists,
//    errors of the call.
// 3. Amplicon3 is compared with ../src/amplicon3_core.
//
// Exit status 1 if a test fails.
//
// Copyright (c) 2026-2027 Andreas Untergasser
// This file is part of primer3 and is distributed under the terms of the GNU
// General Public License, version 2 or (at your option) any later version.
// See the file LICENSE in the source distribution.

import fs from 'node:fs';
import path from 'node:path';
import { spawnSync } from 'node:child_process';
import { isDeepStrictEqual } from 'node:util';
import createPrimer3 from './dist/primer3.mjs';
import createAmplicon3 from './dist/amplicon3.mjs';

const TEST_DIR = path.join(import.meta.dirname, '..', 'test');
const SRC_DIR = path.join(import.meta.dirname, '..', 'src');

// Inputs of the other programs
const OTHER_PROGRAMS = ['dpal', 'dpal_long', 'masker', 'thal', 'thal_long',
  'thal_batch', 'thal_batch_hairpin'];

// Inputs that take more than ten seconds; run them by name
const SLOW = ['primer_lib_amb_codes', 'primer_template_mispriming_struct',
  'primer_thermod_align', 'primer_sec_struct_thal'];

// The tags with the name of a file or a directory
const PATH_TAGS = ['PRIMER_MISPRIMING_LIBRARY',
  'PRIMER_INTERNAL_MISHYB_LIBRARY', 'PRIMER_MASK_KMERLIST_PATH',
  'PRIMER_THERMODYNAMIC_PARAMETERS_PATH'];

let failures = 0;

function report(name, problems) {
  if (problems.length === 0) {
    console.log(`${name}...[OK]`);
    return;
  }
  failures++;
  console.log(`${name}...[FAILED]`);
  for (const problem of problems.slice(0, 5)) {
    console.log(`   ${problem}`);
  }
}

function runProgram(name, args, input) {
  const run = spawnSync(path.join(SRC_DIR, name), args,
    { input, cwd: TEST_DIR, encoding: 'utf8', maxBuffer: 2 ** 28 });
  if (run.error) {
    console.log(`Cannot run ${name}, build it first: cd ../src && make`);
    process.exit(1);
  }
  return run;
}

// ---------------------------------------------------------------------
// 1. runText() and primer3_core

// The records of a Boulder-IO file as objects. Each object also has the
// PRIMER_ tags of the records before, because every call of the module starts
// with the default settings.
function readRecords(file) {
  const records = [];
  const settings = {};
  let tags = {};
  for (const line of fs.readFileSync(file, 'utf8').split(/\r?\n/)) {
    if (line === '=') {
      records.push({ ...settings, ...tags });
      tags = {};
      continue;
    }
    const position = line.indexOf('=');
    const tag = line.slice(0, position);
    const value = line.slice(position + 1);
    if (position <= 0 || tag === 'P3_FILE_FLAG') {
      continue;     // P3_FILE_FLAG would write files into ../test
    }
    if (tag.startsWith('PRIMER_')) {
      settings[tag] = value;
    } else if (tag in tags && /TARGET|EXCLUDED_REGION/.test(tag)) {
      tags[tag] += ` ${value}`;     // a repeated tag adds regions
    } else {
      tags[tag] = value;
    }
  }
  return records;
}

// Copy a file or directory into the file system of the module, to the same
// path relative to /test
function copyToModule(primer3, name) {
  const source = path.join(TEST_DIR, name);
  const target = path.posix.join('/test', name);
  if (!fs.existsSync(source) || primer3.FS.analyzePath(target).exists) {
    return;
  }
  if (fs.statSync(source).isDirectory()) {
    primer3.FS.mkdirTree(target);
    for (const entry of fs.readdirSync(source)) {
      copyToModule(primer3, path.join(name, entry));
    }
  } else {
    primer3.FS.mkdirTree(path.posix.dirname(target));
    primer3.FS.writeFile(target, fs.readFileSync(source));
  }
}

function copyFilesOfRecord(primer3, tags) {
  for (const tag of PATH_TAGS) {
    if (tags[tag]) {
      copyToModule(primer3, tags[tag]);
    }
  }
  if (tags.PRIMER_MASK_TEMPLATE === '1') {
    for (const file of fs.readdirSync(path.join(TEST_DIR, '../kmer_lists'))) {
      copyToModule(primer3, `../kmer_lists/${file}`);
    }
  }
}

// The lines that primer3_core prints for the tags, without the input
function outputOfProgram(tags) {
  const input = Object.entries(tags).map(([tag, value]) => `${tag}=${value}`);
  const run = runProgram('primer3_core', ['--strict_tags'],
    [...input, '=', ''].join('\n'));
  const lines = run.stdout.split('\n');
  return lines.slice(input.length, lines.lastIndexOf('='));
}

function compareRecord(primer3, tags) {
  copyFilesOfRecord(primer3, tags);
  const lines = outputOfProgram(tags);
  const result = Object.entries(primer3.runText(tags));
  for (let i = 0; i < Math.max(lines.length, result.length); i++) {
    const line = (result[i] ?? ['nothing', '']).join('=');
    if (line !== lines[i]) {
      return `primer3_core: ${lines[i]}, module: ${line}`;
    }
  }
  return null;
}

function testRecords(primer3, name) {
  const records = readRecords(path.join(TEST_DIR, `${name}_input`));
  const problems = [];
  records.forEach((tags, i) => {
    const problem = compareRecord(primer3, tags);
    if (problem !== null) {
      problems.push(`record ${i + 1}: ${problem}`);
    }
  });
  report(`${name} (${records.length} records)`, problems);
}

// ---------------------------------------------------------------------
// 2. run() and the errors of a call

// Is value the number that is printed as text, such as 59.023 or 1.2e-05?
function isNumberOf(value, text) {
  const [digits, exponent] = text.split('e');
  const decimals = (digits.split('.')[1] ?? '').length;
  const unit = 10 ** (Number(exponent ?? 0) - decimals);
  return typeof value === 'number'
    && Math.abs(value - Number(text)) <= 0.500001 * unit;
}

// Does run() return the same as runText(), with the right type?
function isValueOf(value, text) {
  if (typeof value === 'string') {
    return value === text;
  }
  if (Array.isArray(value)) {
    const comma = text.indexOf(',');
    const second = text.slice(comma + 1).trim();
    return value.length === 2 && isNumberOf(value[0], text.slice(0, comma))
      && (value[1] === second || isNumberOf(value[1], second));
  }
  return isNumberOf(value, text);
}

function testValues(primer3, template) {
  const tags = {
    SEQUENCE_TEMPLATE: template,
    PRIMER_PICK_INTERNAL_OLIGO: true,
    PRIMER_SECONDARY_STRUCTURE_ALIGNMENT: 1,
    PRIMER_PRODUCT_SIZE_RANGE: '75-150',
    PRIMER_OPT_TM: null,
    PRIMER_MISPRIMING_LIBRARY: [['H\u00e4ufig*2', template.slice(0, 60)],
      ['other', template.slice(50, 100)]],
    PRIMER_MAX_LIBRARY_MISPRIMING: 100,
    PRIMER_PAIR_MAX_LIBRARY_MISPRIMING: 200
  };
  const values = primer3.run(tags);
  const texts = primer3.runText(tags);
  const problems = [];
  if (!isDeepStrictEqual(Object.keys(values), Object.keys(texts))) {
    problems.push('run() and runText() give different tags');
  }
  for (const [tag, text] of Object.entries(texts)) {
    if (!isValueOf(values[tag], text)) {
      problems.push(`${tag}: ${values[tag]} and ${text}`);
    }
  }
  const types = {
    PRIMER_LEFT_EXPLAIN: 'string', PRIMER_LEFT_0: 'object',
    PRIMER_LEFT_0_TM: 'number', PRIMER_PAIR_0_PRODUCT_SIZE: 'number',
    PRIMER_INTERNAL_0_SEQUENCE: 'string',
    PRIMER_LEFT_0_LIBRARY_MISPRIMING: 'object'
  };
  for (const [tag, type] of Object.entries(types)) {
    if (typeof values[tag] !== type) {
      problems.push(`${tag} is ${values[tag]}, not a ${type}`);
    }
  }
  if (!JSON.stringify(values).includes('H\u00e4ufig')) {
    problems.push('the name of the library sequence is missing');
  }
  report('run()', problems);
}

// A library as a list gives the same as in a file
function testLibraries(primer3, template) {
  const tags = { SEQUENCE_TEMPLATE: template,
    PRIMER_PRODUCT_SIZE_RANGE: '75-150' };
  const sequence = template.slice(20, 90);
  primer3.FS.writeFile('/library.fa', `>repeat*1.5\n${sequence}\n`);
  const fromFile = primer3.run({ ...tags,
    PRIMER_MISPRIMING_LIBRARY: '/library.fa' });
  const fromList = primer3.run({ ...tags,
    PRIMER_MISPRIMING_LIBRARY: [['repeat*1.5', sequence]] });
  const problems = [];
  if (!isDeepStrictEqual(fromFile, fromList)) {
    problems.push('the list gives another result than the file');
  }
  if (isDeepStrictEqual(primer3.run(tags), fromList)) {
    problems.push('the library has no effect');
  }
  report('libraries as lists', problems);
}

// Every call starts with the default settings. The thermodynamic tables and
// the path of the k-mer lists are the critical ones: the library keeps them
// for the whole process.
function testNoState(primer3) {
  // The Tm of this hairpin differs between the two sets of tables
  const tags = { PRIMER_TASK: 'check_primers', PRIMER_PICK_ANYWAY: 1,
    SEQUENCE_PRIMER: 'AACAAACGGTCAGCGGGTTT' };
  const masking = { ...tags, PRIMER_MASK_TEMPLATE: 1 };
  const problems = [];

  copyToModule(primer3, 'primer3_config');
  const before = primer3.run(tags);
  const other = primer3.run({ ...tags, PRIMER_MIN_SIZE: 21, PRIMER_OPT_SIZE: 21,
    PRIMER_THERMODYNAMIC_PARAMETERS_PATH: 'primer3_config/' });
  if (other.PRIMER_LEFT_0_HAIRPIN_TH === before.PRIMER_LEFT_0_HAIRPIN_TH) {
    problems.push('the other tables have no effect');
  }
  if (!isDeepStrictEqual(before, primer3.run(tags))) {
    problems.push('settings or tables stay for the next call');
  }

  const wrongPath = primer3.run({ ...masking,
    PRIMER_MASK_KMERLIST_PATH: '/nowhere/' });
  if (!String(wrongPath.PRIMER_ERROR).includes('/nowhere/')) {
    problems.push(`k-mer lists: ${wrongPath.PRIMER_ERROR}`);
  }
  if (String(primer3.run(masking).PRIMER_ERROR).includes('/nowhere/')) {
    problems.push('the path of the k-mer lists stays for the next call');
  }
  report('no settings from earlier calls', problems);
}

function testErrors(primer3, template) {
  const cases = [
    [{}, 'Missing SEQUENCE_TEMPLATE tag'],
    [{ PRIMER_OPT_SIZ: 20, PRIMER_X: 1 },
      'Unrecognized tag: PRIMER_OPT_SIZ; Unrecognized tag: PRIMER_X'],
    [{ PRIMER_OPT_SIZE: { size: 20 } },
      'Need a string, number or boolean: PRIMER_OPT_SIZE'],
    [{ SEQUENCE_TARGET: [37, 21] }, 'Unknown library "SEQUENCE_TARGET"'],
    [{ PRIMER_MISPRIMING_LIBRARY: ['ACGTACGT'] },
      'Need a list of [name, sequence]: PRIMER_MISPRIMING_LIBRARY'],
    [{ SEQUENCE_TEMPLATE: template, PRIMER_OPT_SIZE: 'x' },
      'Illegal PRIMER_OPT_SIZE value: x']
  ];
  const problems = [];
  for (const [tags, message] of cases) {
    const result = primer3.run(tags);
    if (!isDeepStrictEqual(result, { PRIMER_ERROR: message })) {
      problems.push(`${JSON.stringify(result)} instead of ${message}`);
    }
  }
  report('errors', problems);
}

// ---------------------------------------------------------------------
// 3. Amplicon3

// Compare run() with the lines TAG=VALUE of amplicon3_core
function compareAmplicon(amplicon3, options) {
  const { sequence, ...numbers } = options;
  let output = '2';
  if (numbers.mf === 0) {
    output = '1';
  }
  const args = Object.entries(numbers).flatMap(([name, value]) =>
    [`-${name}`, String(value)]);
  const run = runProgram('amplicon3_core', ['-o', output, ...args, sequence]);
  const result = amplicon3.run(options);
  const tags = [];

  if ((run.status === 0) !== (result.AMPLICON_ERROR === undefined)) {
    return `exit status ${run.status}, error ${result.AMPLICON_ERROR}`;
  }
  for (const line of run.stdout.split('\n').filter((text) => text !== '')) {
    const [tag, text] = line.split('=');
    const values = [result[tag]].flat();
    const texts = text.split(',');
    const same = values.length === texts.length && values.every((value, i) =>
      value === texts[i] || isNumberOf(value, texts[i]));
    if (!same) {
      const inModule = String(result[tag]).slice(0, 60);
      return `${tag}: ${inModule} and ${text.slice(0, 60)}`;
    }
    tags.push(tag);
  }
  const more = Object.keys(result).filter((tag) =>
    tag !== 'AMPLICON_ERROR' && !tags.includes(tag));
  if (more.length > 0) {
    return `only in the module: ${more}`;
  }
  return null;
}

function testAmplicon3(amplicon3, sequence) {
  const optionSets = [{}, { mv: 20, dv: 3, n: 0.2 }, { mv: 5 },
    { dmso: 5, dmso_fact: 0.5, formamid: 0.8 }, { sc: 0 }, { mf: 0 },
    { fs: 82.5 }, { fs: 82.5, mf: 0 }, { fs: 20 }, { fs: 100 }, { tp: 0 },
    { sc: 2 }, { mv: 0, dv: 0 }, { dmso: 101 }, { mv: -1 }, { sc: 3 }];
  const sequences = [sequence, 'AT'.repeat(40), 'GC'.repeat(60),
    `${sequence.toLowerCase()}NNRY-`, 'ACGTACGTACGTACGTACG', 'NNNN'];
  const problems = [];
  for (const current of sequences) {
    for (const options of optionSets) {
      const problem = compareAmplicon(amplicon3,
        { sequence: current, ...options });
      if (problem !== null) {
        const start = current.slice(0, 12);
        problems.push(`${JSON.stringify(options)} ${start}: ${problem}`);
      }
    }
  }
  for (const options of [{}, { sequence, mw: 50 }, { sequence, mv: '50' },
    { sequence, mv: NaN }, { sequence, sc: 0.5 }]) {
    const result = amplicon3.run(options);
    if (Object.keys(result).join() !== 'AMPLICON_ERROR') {
      problems.push(`no error with ${JSON.stringify(options)}`);
    }
  }
  report('Amplicon3', problems);
}

// ---------------------------------------------------------------------

const primer3 = await createPrimer3();
primer3.FS.mkdir('/test');
primer3.FS.chdir('/test');

const names = process.argv.slice(2);
if (names.length > 0) {
  names.forEach((name) => testRecords(primer3, name));
} else {
  const [example] = readRecords(path.join(TEST_DIR, '../example'));
  const template = example.SEQUENCE_TEMPLATE;
  testValues(primer3, template);
  testLibraries(primer3, template);
  testNoState(primer3);
  testErrors(primer3, template);
  testAmplicon3(await createAmplicon3(), template);
  for (const file of fs.readdirSync(TEST_DIR)) {
    const name = file.replace(/_input$/, '');
    if (name !== file && !OTHER_PROGRAMS.includes(name)
        && !SLOW.includes(name)) {
      testRecords(primer3, name);
    }
  }
}

if (failures > 0) {
  console.log(`RESULT: ${failures} FAILED`);
  process.exit(1);
}
console.log('RESULT: ALL TESTS PASSED');
