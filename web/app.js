/* app.js: the page. Genomes in, options, one run in a worker (worker.js),
 * then the alignments to download and their LCBs drawn (lcbview.js). */
(function () {
	'use strict';
	var $ = function (id) { return document.getElementById(id); };
	var genomes = []; // { name, file, bytes: Uint8Array, seqs, length }
	var worker = null, started = 0, urls = [];
	var view = new LcbView($('viewer'), $('tooltip'));
	var aln = new AlnView($('aln'));
	var result = null; // the last run's { xmfa text, tracks, lcbs }
	var ran = null;    // the genomes and tree of the run going or last run
	aln.onClose = function () { view.selected = -1; view.draw(); };
	view.onSelect = function (i, g, pos) {
		if (!result) return;
		var lcb = result.lcbs[i];
		var rows = lcb.rows.slice().sort(function (a, b) { return a.g - b.g; });
		var ref = rows.findIndex(function (r) { return r.g === g; });
		aln.set({
			title: 'LCB ' + (i + 1) + ' of ' + result.lcbs.length,
			info: rows.length + ' genomes',
			file: 'lcb' + (i + 1) + '.fa',
			rows: rows.map(function (r) {
				var gen = result.genomes[r.g];
				return { name: gen.name, plus: r.plus, start: r.start, end: r.end,
					text: xmfaRow(result.xmfa, r), contigs: gen.contigs };
			}),
			ref: ref, pos: pos,
		});
		$('aln').scrollIntoView({ behavior: 'smooth', block: 'nearest' });
	};
	var STORE = 'icactus-options';

	/* ---- genomes ---- */

	function fmtBp(n) {
		return n >= 1e6 ? (n / 1e6).toFixed(2) + ' Mb' : n >= 1e3 ? (n / 1e3).toFixed(1) + ' kb' : n + ' bp';
	}

	// sequences and bases of a FASTA, and each sequence's name and length;
	// null if it is not one
	function scanFasta(b) {
		var i = 0;
		while (i < b.length && (b[i] === 32 || b[i] === 10 || b[i] === 13)) i++;
		if (b[i] !== 62) return null; // '>'
		var seqs = 0, len = 0, head = false, start = true, contigs = [], name = null, cur = null;
		for (; i < b.length; i++) {
			var c = b[i];
			if (start && c === 62) { head = true; seqs++; name = []; cur = { name: '', length: 0 }; contigs.push(cur); start = false; continue; }
			start = c === 10;
			if (head) {
				if (c === 10) {
					head = false;
					if (name) cur.name = String.fromCharCode.apply(null, name).replace(/\r$/, '');
					if (!cur.name) cur.name = 'seq' + seqs;
				}
				else if (name && (c === 32 || c === 9 || c === 13)) { cur.name = String.fromCharCode.apply(null, name); name = null; }
				else if (name && name.length < 200) name.push(c);
				continue;
			}
			if (c !== 10 && c !== 13 && c !== 32) { len++; cur.length++; }
		}
		if (head && cur && !cur.name) cur.name = name && name.length ? String.fromCharCode.apply(null, name) : 'seq' + seqs;
		return { seqs: seqs, length: len, contigs: contigs };
	}

	function baseName(file) {
		var n = file.replace(/^.*[\\/]/, '').replace(/\.gz$/i, '').replace(/\.(fa|fasta|fna|fas|txt|seq)$/i, '');
		n = n.replace(/[^A-Za-z0-9_]+/g, '_').replace(/^_+|_+$/g, '') || 'genome';
		if (/^[0-9]/.test(n)) n = 'g' + n;
		var base = n, k = 2;
		while (genomes.some(function (g) { return g.name === n; })) n = base + '_' + k++;
		return n;
	}

	function gunzip(bytes) {
		if (typeof DecompressionStream === 'undefined') return Promise.reject(new Error('this browser cannot unpack .gz'));
		var s = new Blob([bytes]).stream().pipeThrough(new DecompressionStream('gzip'));
		return new Response(s).arrayBuffer().then(function (b) { return new Uint8Array(b); });
	}

	function addFile(name, bytes) {
		var gz = bytes[0] === 0x1f && bytes[1] === 0x8b;
		return (gz ? gunzip(bytes) : Promise.resolve(bytes)).then(function (b) {
			var s = scanFasta(b);
			if (!s || s.length === 0) throw new Error(name + ' is not a FASTA file');
			genomes.push({ name: baseName(name), file: name, bytes: b, seqs: s.seqs, length: s.length, contigs: s.contigs });
		});
	}

	function addFiles(list) {
		var errs = [];
		var all = Array.prototype.map.call(list, function (f) {
			return f.arrayBuffer().then(function (ab) { return addFile(f.name, new Uint8Array(ab)); })
				.catch(function (e) { errs.push(e.message); });
		});
		return Promise.all(all).then(function () {
			renderGenomes();
			if (errs.length) setStatus(errs.join('; '), 'err');
		});
	}

	function renderGenomes() {
		var tb = $('genome-table').querySelector('tbody');
		tb.innerHTML = '';
		genomes.forEach(function (g, i) {
			var tr = document.createElement('tr');
			var name = document.createElement('input');
			name.type = 'text'; name.className = 'name'; name.value = g.name; name.spellcheck = false;
			name.addEventListener('input', function () { g.name = name.value.trim(); validate(); });
			var td = document.createElement('td'); td.appendChild(name); tr.appendChild(td);
			[g.file, g.seqs, fmtBp(g.length)].forEach(function (v, k) {
				var c = document.createElement('td'); c.textContent = v; if (k) c.className = 'num'; tr.appendChild(c);
			});
			var rm = document.createElement('button');
			rm.className = 'remove'; rm.title = 'Remove'; rm.textContent = '×';
			rm.addEventListener('click', function () { genomes.splice(i, 1); renderGenomes(); });
			td = document.createElement('td'); td.appendChild(rm); tr.appendChild(td);
			tb.appendChild(tr);
		});
		$('genome-table').hidden = genomes.length === 0;
		$('genomes-empty').hidden = genomes.length > 0;
		var total = genomes.reduce(function (a, g) { return a + g.length; }, 0);
		$('genome-summary').textContent = genomes.length
			? genomes.length + ' genome' + (genomes.length > 1 ? 's' : '') + ', ' + fmtBp(total)
			: 'No genomes yet';
		validate();
	}

	/* ---- tree and options ---- */

	function treeLeaves(nw) {
		var names = [], re = /[(,]\s*([^(),:;\s]+)/g, m;
		while ((m = re.exec(nw))) names.push(m[1]);
		return names;
	}

	// what is wrong with the input, '' if nothing
	function validate() {
		var msg = '', names = {}, inputs = document.querySelectorAll('#genome-table input.name');
		genomes.forEach(function (g, i) {
			var bad = !/^[A-Za-z_][A-Za-z0-9_]*$/.test(g.name) || names[g.name];
			names[g.name] = true;
			if (inputs[i]) inputs[i].classList.toggle('bad', !!bad);
			if (bad && !msg) msg = 'Genome names: letters, digits and _, not starting with a digit, each once.';
		});
		if (!msg && genomes.length < 2) msg = genomes.length ? 'Add at least one more genome.' : '';
		var tree = $('tree').value.trim(), tmsg = '';
		if (tree) {
			if (!/^\(.*\);$/.test(tree)) tmsg = 'A Newick tree starts with ( and ends with );';
			else {
				var leaves = treeLeaves(tree), missing = genomes.filter(function (g) { return leaves.indexOf(g.name) < 0; });
				if (missing.length) tmsg = 'Not in the tree: ' + missing.map(function (g) { return g.name; }).join(', ');
			}
		}
		$('tree-msg').textContent = tmsg;
		var ok = !msg && !tmsg && genomes.length >= 2 && $('engine').classList.contains('ready');
		$('run').disabled = !ok || !!worker;
		if (msg && !worker) setStatus(msg, 'err');
		else if (!worker && $('status').classList.contains('bad')) setStatus('');
		updateCmd();
		return msg || tmsg;
	}

	function options() {
		return {
			threads: +$('threads').value,
			mapper: $('mapper').value,
			lcbweight: Math.max(0, Math.round(+$('lcbweight').value || 0)),
			rootonly: $('rootonly').checked,
		};
	}

	function args() {
		var o = options(), a = ['align', '-t', String(o.threads)];
		if (o.mapper !== 'auto') a.push('--mapper', o.mapper);
		if (o.lcbweight !== 1000) a.push('--lcbMinWeight', String(o.lcbweight));
		if (o.rootonly) a.push('--root-only');
		a.push('--xmfa', 'alignment.xmfa', 'seqfile.txt', 'alignment.maf');
		return a;
	}

	function updateCmd() {
		$('cmdline').textContent = 'icactus ' + args().join(' ');
		try { localStorage.setItem(STORE, JSON.stringify(options())); } catch (e) { /* private mode */ }
	}

	function seqfile() {
		var lines = [];
		var tree = $('tree').value.trim();
		if (tree) lines.push(tree);
		genomes.forEach(function (g) { lines.push(g.name + ' ' + g.name + '.fa'); });
		return lines.join('\n') + '\n';
	}

	/* ---- run ---- */

	// cls: 'ok', 'err' or none; while a run goes, with a spinner
	function setStatus(text, cls) {
		var el = $('status');
		el.textContent = text;
		el.className = 'status' + (cls === 'ok' ? ' good' : cls === 'err' ? ' bad' : '');
		if (worker && !cls && text) {
			var sp = document.createElement('span');
			sp.className = 'spinner';
			el.insertBefore(sp, el.firstChild);
		}
	}

	function setEngine(state, text, title) {
		$('engine').className = 'engine ' + state;
		$('engine-text').textContent = text;
		$('engine').title = title || '';
	}

	function log(text) {
		var el = $('log'), atEnd = el.scrollTop + el.clientHeight >= el.scrollHeight - 4;
		el.textContent += text;
		if (atEnd) el.scrollTop = el.scrollHeight;
		var m = /\] (.*)\n?$/.exec(text.trim().split('\n').pop());
		if (m && worker) setStatus(m[1] + ' (' + ((Date.now() - started) / 1000).toFixed(0) + ' s)');
	}

	function run() {
		if (validate()) return;
		var files = { 'seqfile.txt': new TextEncoder().encode(seqfile()) };
		genomes.forEach(function (g) { files[g.name + '.fa'] = g.bytes.slice(); });
		// what is aligned: the page may be edited while it runs
		ran = {
			genomes: genomes.map(function (g) { return { name: g.name, length: g.length, contigs: g.contigs }; }),
			tree: $('tree').value.trim(),
		};
		var a = args();
		$('log').textContent = '$ icactus ' + a.join(' ') + '\n';
		$('log-box').open = true;
		$('results').hidden = true;
		$('run').disabled = true;
		$('cancel').hidden = false;
		started = Date.now();
		setStatus('Starting…');
		worker = new Worker('worker.js');
		worker.onmessage = function (ev) {
			var d = ev.data;
			if (d.type === 'stderr') return log(d.text);
			stop();
			if (d.type === 'error') return setStatus('Failed: ' + d.message, 'err');
			var secs = ((Date.now() - started) / 1000).toFixed(1);
			if (d.code !== 0) return setStatus('icactus stopped with an error (exit status ' + d.code + '): see the log', 'err');
			setStatus('Done in ' + secs + ' s', 'ok');
			$('log-box').open = false;
			show(d.files, secs);
		};
		worker.onerror = function (e) { stop(); setStatus('Failed: ' + (e.message || 'the worker stopped'), 'err'); };
		var transfer = Object.keys(files).map(function (n) { return files[n].buffer; });
		worker.postMessage({ args: a, files: files, threads: options().threads }, transfer);
	}

	function stop() {
		if (worker) worker.terminate();
		worker = null;
		$('cancel').hidden = true;
		validate();
	}

	/* ---- result ---- */

	function show(files, secs) {
		urls.forEach(URL.revokeObjectURL); urls = [];
		var dec = new TextDecoder();
		var xmfa = files['alignment.xmfa'] ? dec.decode(files['alignment.xmfa']) : '';
		var parsed = parseXmfa(xmfa);
		// XMFA genomes are its files, NAME.fa
		var order = parsed.files.map(function (f) { return f.replace(/\.fa$/, ''); });
		var byName = {};
		ran.genomes.forEach(function (g) { byName[g.name] = g; });
		var tracks = ran.genomes.map(function (g) { return { name: g.name, length: g.length }; });
		var trackOf = order.map(function (n) { return tracks.findIndex(function (t) { return t.name === n; }); });
		var lcbs = parsed.lcbs.map(function (l) {
			return { rows: l.rows.map(function (r) { return { g: trackOf[r.g], start: r.start, end: r.end, plus: r.plus, s0: r.s0, s1: r.s1 }; })
				.filter(function (r) { return r.g >= 0; }) };
		}).filter(function (l) { return l.rows.length >= 2; });
		// coverage: bases in LCBs, per genome
		var cov = tracks.map(function () { return 0; });
		lcbs.forEach(function (l) { l.rows.forEach(function (r) { cov[r.g] += r.end - r.start + 1; }); });
		var mafBlocks = 0, maf = files['alignment.maf'];
		if (maf) for (var i = 0; i < maf.length - 1; i++) if (maf[i] === 10 && maf[i + 1] === 97) mafBlocks++; // "\na"
		var stats = [
			[secs + ' s', 'time'],
			[lcbs.length, 'LCBs'],
			[mafBlocks.toLocaleString('en-US'), 'MAF blocks'],
			[(100 * cov.reduce(function (a, b) { return a + b; }, 0) /
				tracks.reduce(function (a, t) { return a + t.length; }, 0)).toFixed(1) + '%', 'of the bases in LCBs'],
		];
		$('summary').innerHTML = '';
		stats.forEach(function (s) {
			var d = document.createElement('div'); d.className = 'stat';
			var b = document.createElement('b'); b.textContent = s[0];
			var sp = document.createElement('span'); sp.textContent = s[1];
			d.appendChild(b); d.appendChild(sp); $('summary').appendChild(d);
		});
		var m = /guide tree from the sequences[^:]*: (\(.*;)/.exec($('log').textContent);
		var tree = ran.tree || (m ? m[1] : '');
		$('tree-used').textContent = tree ? (m && !ran.tree ? 'Guide tree: ' : 'Tree: ') + tree : '';
		// downloads
		var dl = $('downloads');
		dl.innerHTML = '';
		var seqfileText = (tree ? tree + '\n' : '') + ran.genomes.map(function (g) { return g.name + ' ' + g.name + '.fa'; }).join('\n') + '\n';
		var items = [
			['alignment.maf', files['alignment.maf'], 'MAF: every alignment, paralogs too'],
			['alignment.xmfa', files['alignment.xmfa'], 'Mauve XMFA: the LCBs'],
			['alignment.xmfa.backbone', files['alignment.xmfa.backbone'], "Mauve's backbone"],
			['seqfile.txt', new TextEncoder().encode(seqfileText), 'the tree and genomes, for icactus'],
			['log.txt', new TextEncoder().encode($('log').textContent), 'the log'],
		];
		items.forEach(function (it) {
			if (!it[1]) return;
			var url = URL.createObjectURL(new Blob([it[1]], { type: 'text/plain' }));
			urls.push(url);
			var a = document.createElement('a');
			a.className = 'btn small' + (it[0] === 'alignment.xmfa' ? ' primary' : '');
			a.href = url; a.download = it[0]; a.title = it[2];
			a.textContent = it[0] + ' ';
			var sm = document.createElement('small'); sm.textContent = fmtBp(it[1].length).replace('bp', 'B').replace('kb', 'kB').replace('Mb', 'MB');
			a.appendChild(sm);
			dl.appendChild(a);
		});
		$('results').hidden = false;
		result = { xmfa: xmfa, lcbs: lcbs, genomes: ran.genomes.map(function (g) { return { name: g.name, contigs: g.contigs }; }) };
		$('aln').hidden = true;
		view.set(tracks, lcbs);
	}

	/* ---- set up ---- */

	function init() {
		var cores = navigator.hardwareConcurrency || 4, sel = $('threads');
		sel.max = String(Math.max(1, Math.min(8, cores)));
		sel.value = String(Math.min(4, +sel.max));
		try {
			var o = JSON.parse(localStorage.getItem(STORE) || 'null');
			if (o) {
				if (o.threads) sel.value = String(Math.min(+sel.max, o.threads));
				if (o.mapper) $('mapper').value = o.mapper;
				if (o.lcbweight !== undefined) $('lcbweight').value = o.lcbweight;
				$('rootonly').checked = !!o.rootonly;
			}
		} catch (e) { /* ignore */ }
		$('threads-out').textContent = sel.value;
		sel.addEventListener('input', function () { $('threads-out').textContent = sel.value; });
		$('isolation').hidden = !!window.crossOriginIsolated;
		if (!window.crossOriginIsolated) setEngine('fail', 'No threads', 'The page is not cross-origin isolated: see the notice');
		else fetch('icactus.wasm', { method: 'HEAD' }).then(function (r) {
			if (!r.ok) throw new Error('icactus.wasm: HTTP ' + r.status);
			var mb = r.headers.get('content-length');
			setEngine('ready', 'Ready · up to ' + sel.max + ' threads',
				'icactus WebAssembly' + (mb ? ', ' + (mb / 1048576).toFixed(1) + ' MB' : '') + '; ' + cores + ' cores here');
			validate();
		}).catch(function (e) { setEngine('fail', 'Not built', e.message + ' (run make web)'); });
		$('clear').addEventListener('click', function () { genomes = []; renderGenomes(); });
		$('files').addEventListener('change', function (e) { addFiles(e.target.files); e.target.value = ''; });
		var drop = $('drop');
		['dragenter', 'dragover'].forEach(function (t) {
			drop.addEventListener(t, function (e) { e.preventDefault(); drop.classList.add('over'); });
		});
		['dragleave', 'drop'].forEach(function (t) {
			drop.addEventListener(t, function (e) { e.preventDefault(); drop.classList.remove('over'); });
		});
		drop.addEventListener('drop', function (e) { addFiles(e.dataTransfer.files); });
		$('example').addEventListener('click', function () {
			setStatus('Loading the example…');
			Promise.all(['A', 'B', 'C', 'D'].map(function (s) {
				var f = 'strain' + s + '.fa';
				return fetch('examples/' + f).then(function (r) {
					if (!r.ok) throw new Error('cannot load ' + f);
					return r.arrayBuffer();
				}).then(function (b) { return [f, new Uint8Array(b)]; });
			})).then(function (fs) {
				genomes = [];
				return fs.reduce(function (p, f) { return p.then(function () { return addFile(f[0], f[1]); }); }, Promise.resolve());
			}).then(function () { setStatus(''); renderGenomes(); }, function (e) { setStatus(e.message, 'err'); });
		});
		['tree', 'threads', 'mapper', 'lcbweight', 'rootonly'].forEach(function (id) {
			$(id).addEventListener('input', validate);
			$(id).addEventListener('change', validate);
		});
		$('run').addEventListener('click', run);
		$('cancel').addEventListener('click', function () { stop(); setStatus('Cancelled'); });
		document.addEventListener('keydown', function (e) {
			if ((e.ctrlKey || e.metaKey) && e.key === 'Enter' && !$('run').disabled) run();
		});
		renderGenomes();
	}
	init();
})();
