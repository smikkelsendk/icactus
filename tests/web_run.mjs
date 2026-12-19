// The web page's build (web/icactus.js) run in node through the page's own
// runner (web/runner.js), on the in-memory file system as in a browser.
//
//   node tests/web_run.mjs SEQFILE OUTDIR [icactus align options...]
//
// SEQFILE's genomes are read here and handed to the run as NAME.fa (its tree
// line too, if it has one); OUTDIR gets what the run wrote (out.maf,
// out.xmfa, out.xmfa.backbone) and log.txt (its stderr).
import { createRequire } from 'node:module';
import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';

const require = createRequire(import.meta.url);
const root = path.join(path.dirname(fileURLToPath(import.meta.url)), '..');
const { run } = require(path.join(root, 'web/runner.js'));
const createIcactus = require(path.join(root, 'web/icactus.js'));

const [seqfile, outdir, ...extra] = process.argv.slice(2);
if (!seqfile || !outdir) {
	console.error('usage: node tests/web_run.mjs SEQFILE OUTDIR [align options...]');
	process.exit(2);
}
const files = {}, lines = [];
for (const l of fs.readFileSync(seqfile, 'utf8').split('\n')) {
	const t = l.trim();
	if (!t || t.startsWith('#')) continue;
	if (t.startsWith('(')) { lines.unshift(t); continue; }
	const [name, p] = t.split(/\s+/);
	files[name + '.fa'] = fs.readFileSync(path.resolve(p)); // as icactus: relative to the working directory
	lines.push(`${name} ${name}.fa`);
}
files['seqfile.txt'] = lines.join('\n') + '\n';
const threads = Number((extra.join(' ').match(/-t\s*(\d+)/) || [])[1] || 4);
let log = '';
const t0 = Date.now();
const r = await run({
	factory: createIcactus,
	args: ['align', '--xmfa', 'out.xmfa', ...extra, 'seqfile.txt', 'out.maf'],
	files, threads,
	onStderr: (s) => { log += s; process.stderr.write(s); },
});
fs.mkdirSync(outdir, { recursive: true });
for (const [n, b] of Object.entries(r.files)) {
	if (n.includes('/')) continue;
	fs.writeFileSync(path.join(outdir, n), b);
}
fs.writeFileSync(path.join(outdir, 'log.txt'), log);
console.error(`exit ${r.code}, ${((Date.now() - t0) / 1000).toFixed(1)} s, files: ${Object.keys(r.files).filter((n) => !n.includes('/')).join(' ')}`);
process.exit(r.code);
