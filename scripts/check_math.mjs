import fs from 'fs';
import path from 'path';
import { mathjax } from 'mathjax-full/js/mathjax.js';
import { TeX } from 'mathjax-full/js/input/tex.js';
import { SVG } from 'mathjax-full/js/output/svg.js';
import { liteAdaptor } from 'mathjax-full/js/adaptors/liteAdaptor.js';
import { RegisterHTMLHandler } from 'mathjax-full/js/handlers/html.js';
import { AllPackages } from 'mathjax-full/js/input/tex/AllPackages.js';

const adaptor = liteAdaptor();
RegisterHTMLHandler(adaptor);
const tex = new TeX({
  packages: AllPackages.filter((p) => !['bussproofs'].includes(p)),
  formatError: (_jax, err) => {
    throw err;
  },
});
const doc = mathjax.document('', {
  InputJax: tex,
  OutputJax: new SVG({ fontCache: 'none' }),
});

const files = process.argv.slice(2);
if (files.length === 0) {
  console.error('Usage: node scripts/check_math.mjs <file1.md> [file2.md ...]');
  process.exit(2);
}

let totalFormulas = 0;
let totalDisplay = 0;
let totalErrors = 0;
let totalPipeInTable = 0;
let totalRawDollar = 0;
const wideBlocks = [];

function escaped(s, index) {
  let backslashes = 0;
  while (index > 0 && s[--index] === '\\') backslashes++;
  return backslashes % 2 !== 0;
}

function inlineMath(line, add) {
  const ticks = [...line.matchAll(/`+/g)];
  let plain = '';
  let start = 0;
  for (let i = 0; i < ticks.length; i++) {
    const opening = ticks[i];
    if (escaped(line, opening.index)) continue;
    const end = ticks.findIndex((tick, j) => j > i && tick[0] === opening[0]);
    if (end === -1) continue;
    const closing = ticks[end];
    const before = opening.index - 1;
    const after = closing.index + closing[0].length;
    const math = line[before] === '$' && !escaped(line, before) && line[after] === '$';
    plain += line.slice(start, math ? before : opening.index) + ' ';
    start = after + Number(math);
    if (math) add(line.slice(opening.index + opening[0].length, closing.index));
    i = end;
  }
  return plain + line.slice(start);
}

for (const file of files) {
  const md = fs.readFileSync(file, 'utf8');
  const lines = md.split('\n');
  const items = [];

  let fence = null;
  let buf = [];
  let startLine = 0;
  lines.forEach((line, idx) => {
    const s = line.replace(/^(?: {0,3}>[ \t]?)+/, '');
    const marker = s.match(/^ {0,3}(`{3,}|~{3,})(.*)$/);
    if (fence) {
      if (marker && marker[1][0] === fence.delimiter[0] &&
          marker[1].length >= fence.delimiter.length && !marker[2].trim()) {
        if (fence.math) items.push({ display: true, tex: buf.join('\n'), line: startLine, file });
        fence = null;
      } else if (fence.math) {
        buf.push(s);
      }
      return;
    }
    if (marker && (marker[1][0] === '~' || !marker[2].includes('`'))) {
      fence = { delimiter: marker[1], math: marker[2].trim() === 'math' };
      buf = [];
      startLine = idx + 1;
      return;
    }
    const stripped = inlineMath(s, (tex) => {
      items.push({ display: false, tex, line: idx + 1, row: s, file });
    }).replace(/\\(.)/g, (_, char) => char === '$' ? ' ' : char);
    // Skip currency pairs such as `$5 and $10` while flagging bare formulas.
    if (/\$[^\s$`][^$]*\$(?!\d)/.test(stripped)) {
      totalRawDollar++;
      console.error(`BARE-DOLLAR-MATH in ${file}:${idx + 1}: ${line.trim().slice(0, 120)}`);
    }
  });
  if (fence?.math) {
    totalErrors++;
    console.error(`UNCLOSED math fence in ${file} at line ${startLine}`);
  }

  // Render every extracted formula with MathJax and measure width.
  for (const it of items) {
    totalFormulas++;
    if (it.display) totalDisplay++;
    try {
      const node = doc.convert(it.tex, { display: it.display });
      const svg = adaptor.outerHTML(node);
      const w = parseFloat((svg.match(/width="([\d.]+)ex"/) || [])[1] || '0');
      if (it.display && w > 95) {
        wideBlocks.push({ file: path.basename(file), line: it.line, widthEx: w });
      }
    } catch (err) {
      totalErrors++;
      console.error(`TEX-ERROR ${file}:${it.line}: ${err.message}\n  ${it.tex.slice(0, 140)}`);
    }
    if (!it.display && it.row && it.row.trim().startsWith('|') && it.tex.includes('|')) {
      totalPipeInTable++;
      console.error(`PIPE-IN-TABLE ${file}:${it.line}: ${it.tex}`);
    }
  }
}

console.log(
  `checked ${totalFormulas} formulas (${totalDisplay} display) across ${files.length} files: ` +
    `errors=${totalErrors}, pipe_in_table=${totalPipeInTable}, bare_dollar=${totalRawDollar}, wide(>95ex)=${wideBlocks.length}`
);
if (wideBlocks.length > 0) {
  console.log('wide display blocks:', JSON.stringify(wideBlocks));
}

if (totalErrors || totalPipeInTable || totalRawDollar || wideBlocks.length > 0) {
  console.error('MATH CHECK FAILED');
  process.exit(1);
}
console.log('MATH CHECK OK');
