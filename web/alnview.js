/* alnview.js: one LCB's alignment, base by base.
 *
 * Above: the identity profile of the whole LCB (dark: columns where every
 * genome present has the same base; mid: columns that differ; light:
 * bases only one genome has there: insertions, and stretches icactus left
 * unaligned) with the visible window marked; click or drag on it to move.
 * Below: the rows, with each genome's position at the left edge. Scroll
 * sideways or drag to move, Ctrl+wheel to zoom (letters from 8 px a base);
 * pointing at a column shows every genome's base and position there.
 *
 * Positions are Mauve's (the genome's sequences one after the other, from
 * 1); with more than one sequence they are shown as sequence:position. */
(function (root) {
	'use strict';
	// CMAFFT Web's colours: its nucleotide scheme, identity shades and accents
	var BG = { 65: '#64c864', 67: '#6496ff', 71: '#ffb340', 84: '#ff6464' }; // A C G T
	var IDENT = '#3a5a9e', DIFFER = '#b8c8e6', SINGLE = '#ffd9a0';
	var FG = '#1c2433', MUTED = '#6b7587', GAPC = '#a6adba', PANEL = '#f6f7fa', LINE = '#dde2ec';
	var ACCENT = '#2f5bd3', MARK = '#e8590c';
	var CP = 256; // a checkpoint of residue counts every CP columns
	var GAP = 45; // '-'

	function fmt(n) { return n.toLocaleString('en-US'); }
	function el(tag, cls, parent) {
		var e = document.createElement(tag);
		if (cls) e.className = cls;
		if (parent) parent.appendChild(e);
		return e;
	}
	function text(parent, t) { parent.appendChild(document.createTextNode(t)); }

	function AlnView(container) {
		var self = this;
		this.box = container;
		this.rows = [];
		this.ncols = 0;
		this.col0 = 0;
		this.cw = 10;
		this.ref = 0;
		this.mark = -1;
		this.hoverCol = -1;
		this.onClose = null;

		container.innerHTML = '';
		var head = el('div', 'aln-head', container);
		this.title = el('b', '', head);
		this.info = el('span', 'aln-info', head);
		var tools = el('div', 'aln-tools', container);
		var lab = el('label', 'field inline', tools);
		text(lab, 'Reference');
		this.refSel = el('select', '', lab);
		var form = el('form', 'row', tools);
		lab = el('label', 'field inline', form);
		text(lab, 'Position');
		this.goPos = el('input', '', lab);
		this.goPos.type = 'text'; this.goPos.placeholder = 'e.g. 120,000';
		var go = el('button', 'btn small', form); go.textContent = 'Go';
		var checks = el('div', 'checks', tools);
		lab = el('label', '', checks);
		this.diff = el('input', '', lab); this.diff.type = 'checkbox';
		text(lab, 'Dots where a base matches the reference');
		var fa = el('button', 'btn small', tools); fa.type = 'button'; fa.textContent = 'Download as FASTA';
		var close = el('button', 'btn small ghost aln-close', head); close.type = 'button'; close.textContent = 'Close';
		this.msg = el('div', 'aln-msg', container);
		var frame = el('div', 'aln-frame', container);
		this.over = el('canvas', 'aln-overview', frame);
		var wrap = el('div', 'aln-wrap', frame);
		this.canvas = el('canvas', 'aln-canvas', wrap);
		this.tip = el('div', 'aln-tip', wrap); this.tip.hidden = true;
		this.scroll = el('div', 'aln-scroll', frame);
		this.spacer = el('div', '', this.scroll);
		this.spacer.style.height = '1px';
		var hint = el('div', 'hint aln-hint', container);
		hint.textContent = 'Scroll sideways or drag to move, Ctrl+wheel to zoom, click the profile to jump; ' +
			'point at a column for each genome\'s base and position.';

		// moving
		this.scroll.addEventListener('scroll', function () {
			if (self.syncing) { self.syncing = false; return; }
			var room = self.spacer.offsetWidth - self.scroll.clientWidth;
			self.col0 = room > 0 ? self.scroll.scrollLeft / room * self.maxCol0() : 0;
			self.draw();
		});
		this.canvas.addEventListener('wheel', function (e) {
			if (!self.ncols) return;
			e.preventDefault();
			if (e.ctrlKey || e.metaKey) {
				var c = self.colAt(e.offsetX);
				self.cw = Math.min(16, Math.max(self.minCw(), self.cw * Math.pow(1.002, -e.deltaY)));
				self.setCol0(c - (e.offsetX - self.LABEL) / self.cw);
			} else {
				var d = Math.abs(e.deltaX) > Math.abs(e.deltaY) ? e.deltaX : e.deltaY;
				self.setCol0(self.col0 + d / self.cw);
			}
		}, { passive: false });
		var drag = null;
		this.canvas.addEventListener('mousedown', function (e) { drag = { x: e.clientX, c: self.col0 }; self.tip.hidden = true; });
		window.addEventListener('mouseup', function () { drag = null; overDrag = false; });
		window.addEventListener('mousemove', function (e) {
			if (drag) self.setCol0(drag.c - (e.clientX - drag.x) / self.cw);
		});
		this.canvas.addEventListener('mousemove', function (e) { if (!drag) self.point(e.offsetX, e.offsetY); });
		this.canvas.addEventListener('mouseleave', function () { self.hoverCol = -1; self.tip.hidden = true; self.draw(); });
		var overDrag = false;
		function overJump(e) {
			var f = (e.offsetX - self.LABEL) / (self.over.clientWidth - self.LABEL);
			self.setCol0(f * self.ncols - self.visCols() / 2);
		}
		this.over.addEventListener('mousedown', function (e) { overDrag = true; overJump(e); });
		this.over.addEventListener('mousemove', function (e) { if (overDrag) overJump(e); });
		window.addEventListener('resize', function () { if (self.ncols) self.layout(); });

		// tools
		this.refSel.addEventListener('change', function () { self.ref = +self.refSel.value; self.draw(); });
		this.diff.addEventListener('change', function () { self.draw(); });
		function goto() {
			var r = self.ref, p = self.parsePos(r, self.goPos.value);
			if (p === null) { self.msg.textContent = 'Not a position of ' + self.rows[r].name + ' in this LCB: ' + self.goPos.value; return; }
			self.msg.textContent = '';
			self.goTo(r, p);
		}
		form.addEventListener('submit', function (e) { e.preventDefault(); goto(); });
		fa.addEventListener('click', function () { self.download(); });
		close.addEventListener('click', function () {
			container.hidden = true;
			if (self.onClose) self.onClose();
		});
	}

	AlnView.prototype.LABEL = 170;
	AlnView.prototype.RULER = 20;
	AlnView.prototype.ROWH = 18;
	AlnView.prototype.OVERH = 44;

	/* data: { title, info, file (download name), rows: [{ name, plus, start, end, text,
	 *   contigs: [{ name, length }] }], ref (row index), pos (a position of row ref) } */
	AlnView.prototype.set = function (data) {
		var rows = data.rows, n = 0, i, r;
		for (i = 0; i < rows.length; i++) n = Math.max(n, rows[i].text.length);
		this.ncols = n;
		this.file = data.file || 'lcb.fa';
		this.rows = rows.map(function (row) {
			var t = row.text.toUpperCase();
			if (t.length < n) t += '-'.repeat(n - t.length);
			var cp = new Int32Array(Math.ceil(n / CP) + 1), k = 0;
			for (var c = 0; c < n; c++) {
				if (c % CP === 0) cp[c / CP] = k;
				if (t.charCodeAt(c) !== GAP) k++;
			}
			cp[Math.ceil(n / CP)] = k;
			var off = [], o = 0;
			(row.contigs || []).forEach(function (s) { off.push(o); o += s.length; });
			return { name: row.name, plus: row.plus, start: row.start, end: row.end, text: t, cp: cp,
				contigs: row.contigs || [], off: off };
		});
		// column classes: 0 the same base in every genome present (2 or more),
		// 1 different bases, 2 one genome only
		var cls = new Uint8Array(n), R = this.rows;
		for (var c = 0; c < n; c++) {
			var first = -1, present = 0, same = true;
			for (i = 0; i < R.length; i++) {
				var ch = R[i].text.charCodeAt(c);
				if (ch === GAP) continue;
				present++;
				if (first < 0) first = ch;
				else if (ch !== first) same = false;
			}
			cls[c] = present < 2 ? 2 : same ? 0 : 1;
		}
		this.cls = cls;
		this.profile = null;
		var counts = [0, 0, 0];
		for (c = 0; c < n; c++) counts[cls[c]]++;
		this.title.textContent = data.title;
		this.info.textContent = (data.info ? data.info + '; ' : '') + fmt(n) + ' columns: ' +
			(100 * counts[0] / Math.max(1, n)).toFixed(1) + '% identical, ' +
			(100 * counts[1] / Math.max(1, n)).toFixed(1) + '% differing, ' +
			(100 * counts[2] / Math.max(1, n)).toFixed(1) + '% in one genome only';
		this.refSel.innerHTML = '';
		this.rows.forEach(function (row, k) {
			var o = document.createElement('option');
			o.value = k; o.textContent = row.name;
			this.refSel.appendChild(o);
		}, this);
		this.ref = Math.max(0, Math.min(this.rows.length - 1, data.ref || 0));
		this.refSel.value = String(this.ref);
		this.msg.textContent = '';
		this.cw = 10;
		this.mark = -1;
		this.box.hidden = false;
		this.layout();
		if (data.pos !== undefined) this.goTo(this.ref, data.pos);
		else this.setCol0(0);
	};

	/* ---- coordinates ---- */

	AlnView.prototype.plotW = function () { return Math.max(50, this.canvas.clientWidth - this.LABEL); };
	AlnView.prototype.visCols = function () { return this.plotW() / this.cw; };
	AlnView.prototype.minCw = function () { return Math.min(1, this.plotW() / Math.max(1, this.ncols)); };
	AlnView.prototype.maxCol0 = function () { return Math.max(0, this.ncols - this.visCols()); };
	AlnView.prototype.colAt = function (x) { return this.col0 + (x - this.LABEL) / this.cw; };

	// residues of row r before column c
	AlnView.prototype.before = function (r, c) {
		var row = this.rows[r], b = Math.floor(c / CP), k = row.cp[b];
		for (var i = b * CP; i < c; i++) if (row.text.charCodeAt(i) !== GAP) k++;
		return k;
	};
	// the position of row r's k-th residue (from 0)
	AlnView.prototype.posOf = function (r, k) {
		var row = this.rows[r];
		return row.plus ? row.start + k : row.end - k;
	};
	// the column of row r's residue at position p (null if outside the row)
	AlnView.prototype.colOf = function (r, p) {
		var row = this.rows[r];
		if (p < row.start || p > row.end) return null;
		var k = row.plus ? p - row.start : row.end - p;
		var lo = 0, hi = row.cp.length - 1;
		while (lo < hi) { // the last checkpoint with at most k residues before it
			var mid = (lo + hi + 1) >> 1;
			if (row.cp[mid] <= k) lo = mid; else hi = mid - 1;
		}
		var n = row.cp[lo];
		for (var c = lo * CP; c < this.ncols; c++) {
			if (row.text.charCodeAt(c) === GAP) continue;
			if (n === k) return c;
			n++;
		}
		return null;
	};
	// a position as text: sequence:position when the genome has several
	AlnView.prototype.label = function (r, p) {
		var row = this.rows[r];
		if (row.contigs.length < 2) return fmt(p);
		var lo = 0, hi = row.off.length - 1;
		while (lo < hi) {
			var mid = (lo + hi + 1) >> 1;
			if (row.off[mid] < p) lo = mid; else hi = mid - 1;
		}
		return row.contigs[lo].name + ':' + fmt(p - row.off[lo]);
	};
	// "123,456" or "contig:123,456" to a position of row r in this LCB, or null
	AlnView.prototype.parsePos = function (r, s) {
		var row = this.rows[r], t = String(s).trim(), p;
		var m = /^(.+):([\d,]+)$/.exec(t);
		if (m && row.contigs.length) {
			var i = row.contigs.findIndex(function (c) { return c.name === m[1]; });
			if (i < 0) return null;
			p = row.off[i] + +m[2].replace(/,/g, '');
		} else {
			if (!/^[\d,]+$/.test(t)) return null;
			p = +t.replace(/,/g, '');
		}
		return p >= row.start && p <= row.end ? p : null;
	};

	/* ---- moving ---- */

	AlnView.prototype.setCol0 = function (c) {
		this.col0 = Math.max(0, Math.min(this.maxCol0(), c));
		var room = this.spacer.offsetWidth - this.scroll.clientWidth;
		var left = this.maxCol0() > 0 ? Math.round(this.col0 / this.maxCol0() * room) : 0;
		if (this.scroll.scrollLeft !== left) { this.syncing = true; this.scroll.scrollLeft = left; }
		this.draw();
	};

	AlnView.prototype.goTo = function (r, p) {
		var c = this.colOf(r, p);
		if (c === null) return;
		if (this.cw < 8) this.cw = 10;
		this.mark = c;
		this.layout();
		this.setCol0(c - this.visCols() / 2);
	};

	AlnView.prototype.layout = function () {
		// a scrollbar whose length stands for the alignment's (browsers cap
		// element widths, so it is scaled)
		var w = this.scroll.clientWidth || 800;
		this.spacer.style.width = Math.min(4e6, Math.max(w, this.ncols * this.cw * w / this.plotW())) + 'px';
		this.profile = null;
		this.setCol0(this.col0);
	};

	/* ---- drawing ---- */

	function sizeCanvas(c, h) {
		var dpr = window.devicePixelRatio || 1, w = c.clientWidth;
		c.style.height = h + 'px';
		c.width = Math.round(w * dpr); c.height = Math.round(h * dpr);
		var ctx = c.getContext('2d');
		ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
		ctx.clearRect(0, 0, w, h);
		return ctx;
	}

	AlnView.prototype.draw = function () {
		if (!this.ncols || this.box.hidden) return;
		this.drawOverview();
		this.drawRows();
	};

	AlnView.prototype.drawOverview = function () {
		var c = this.over, H = this.OVERH, L = this.LABEL, ctx = sizeCanvas(c, H);
		var W = Math.max(1, Math.floor(c.clientWidth - L)), n = this.ncols;
		if (!this.profile || this.profile.w !== W) { // fractions per pixel
			var p = { w: W, f: new Float32Array(W * 3) }, cls = this.cls;
			for (var x = 0; x < W; x++) {
				var a = Math.floor(x * n / W), b = Math.max(a + 1, Math.floor((x + 1) * n / W)), k = [0, 0, 0];
				for (var i = a; i < b && i < n; i++) k[cls[i]]++;
				var t = Math.max(1, b - a);
				p.f[3 * x] = k[0] / t; p.f[3 * x + 1] = k[1] / t; p.f[3 * x + 2] = k[2] / t;
			}
			this.profile = p;
		}
		var f = this.profile.f, h = H - 6;
		ctx.fillStyle = PANEL;
		ctx.fillRect(0, 0, L, H);
		ctx.fillStyle = LINE;
		ctx.fillRect(L - 1, 0, 1, H);
		ctx.fillStyle = '#eef1f6';
		ctx.fillRect(L, 3, W, h);
		var colours = [IDENT, DIFFER, SINGLE];
		for (var x2 = 0; x2 < W; x2++) {
			var y = 3 + h;
			for (var j = 0; j < 3; j++) {
				var v = f[3 * x2 + j] * h;
				if (v <= 0) continue;
				ctx.fillStyle = colours[j];
				ctx.fillRect(L + x2, y - v, 1, v);
				y -= v;
			}
		}
		// the visible window
		var x0 = L + this.col0 / n * W, x1 = L + Math.min(n, this.col0 + this.visCols()) / n * W;
		ctx.strokeStyle = ACCENT; ctx.lineWidth = 2;
		ctx.strokeRect(x0, 2, Math.max(3, x1 - x0), H - 4);
		ctx.font = '12px system-ui, sans-serif';
		ctx.textBaseline = 'middle';
		ctx.fillStyle = FG;
		ctx.fillText('Identity', 8, H / 2 - 7);
		ctx.font = '11px system-ui, sans-serif';
		ctx.fillStyle = MUTED;
		ctx.fillText('whole LCB', 8, H / 2 + 8);
	};

	AlnView.prototype.drawRows = function () {
		var R = this.rows, L = this.LABEL, RH = this.ROWH, top = this.RULER, cw = this.cw;
		var H = top + (R.length + 1) * RH + 6;
		var ctx = sizeCanvas(this.canvas, H), W = this.canvas.clientWidth;
		var c0 = Math.floor(this.col0), c1 = Math.min(this.ncols, Math.ceil(this.col0 + this.visCols()));
		var xOf = function (c) { return L + (c - this.col0) * cw; }.bind(this);
		ctx.fillStyle = PANEL;
		ctx.fillRect(0, 0, L, H);
		ctx.fillRect(L, 0, W - L, top);
		ctx.fillStyle = LINE;
		ctx.fillRect(L - 1, 0, 1, H);
		ctx.fillRect(0, top - 1, W, 1);
		ctx.fillRect(0, top + R.length * RH + 1, W, 1);
		ctx.save();
		ctx.beginPath(); ctx.rect(L, 0, W - L, H); ctx.clip();
		// ruler: alignment columns
		var step = 1, e10 = 1;
		while (step * cw < 70) { // 1 2 5 10 20 50 ...
			if (step === e10) step = 2 * e10;
			else if (step === 2 * e10) step = 5 * e10;
			else step = e10 *= 10;
		}
		ctx.font = '11px system-ui, sans-serif';
		ctx.textBaseline = 'middle';
		ctx.fillStyle = MUTED; ctx.strokeStyle = GAPC;
		for (var t = Math.ceil((c0 + 1) / step) * step; t <= c1; t += step) {
			var tx = xOf(t - 0.5);
			ctx.beginPath(); ctx.moveTo(tx + 0.5, top - 6); ctx.lineTo(tx + 0.5, top - 1); ctx.stroke();
			ctx.fillText(fmt(t), tx + 3, top - 11);
		}
		if (cw < 1) this.drawSummary(ctx, c0, c1);
		else this.drawBases(ctx, c0, c1);
		ctx.restore();
		this.drawLabels(ctx, c0);
	};

	/* under 1 px a column: per pixel and row, a bar as high as the share of
	 * columns with a base of that row, red as the share that differ (from
	 * the reference with dots on, else from each other) */
	AlnView.prototype.drawSummary = function (ctx, c0, c1) {
		var R = this.rows, RH = this.ROWH, top = this.RULER, L = this.LABEL, cls = this.cls;
		var W = Math.ceil((c1 - c0) * this.cw), diff = this.diff.checked, ref = R[this.ref].text;
		for (var x = 0; x < W; x++) {
			var a = Math.floor(this.col0 + x / this.cw), b = Math.min(c1, Math.floor(this.col0 + (x + 1) / this.cw));
			if (b <= a) b = a + 1;
			var ident = 0, tot = b - a;
			for (var c = a; c < b; c++) if (cls[c] === 0) ident++;
			for (var r = 0; r < R.length; r++) {
				var t = R[r].text, have = 0, dif = 0;
				for (c = a; c < b; c++) {
					var ch = t.charCodeAt(c);
					if (ch === GAP) continue;
					have++;
					if (diff ? r !== this.ref && ch !== ref.charCodeAt(c) && ref.charCodeAt(c) !== GAP : cls[c] === 1) dif++;
				}
				if (!have) continue;
				var y = top + r * RH, h = (RH - 2) * have / tot;
				ctx.fillStyle = '#c9d1de';
				ctx.fillRect(L + x, y + RH - 1 - h, 1, h);
				if (dif) {
					ctx.fillStyle = 'rgba(214,69,65,' + Math.min(1, 0.25 + 4 * dif / have).toFixed(2) + ')';
					ctx.fillRect(L + x, y + RH - 1 - h, 1, Math.max(1, h * Math.min(1, 4 * dif / have)));
				}
			}
			var yc = top + R.length * RH, hc = (RH - 6) * ident / tot;
			ctx.fillStyle = IDENT;
			ctx.fillRect(L + x, yc + RH - 3 - hc, 1, hc);
		}
	};

	AlnView.prototype.drawBases = function (ctx, c0, c1) {
		var R = this.rows, L = this.LABEL, RH = this.ROWH, top = this.RULER, cw = this.cw;
		var letters = cw >= 8, diff = this.diff.checked, ref = R[this.ref].text, cls = this.cls;
		var xOf = function (c) { return L + (c - this.col0) * cw; }.bind(this);
		ctx.font = '12px ui-monospace, SFMono-Regular, Menlo, Consolas, monospace';
		ctx.textAlign = 'center';
		for (var r = 0; r < R.length; r++) {
			var row = R[r].text, y = top + r * RH;
			var bw = Math.max(cw, 1);
			for (var c = c0; c < c1; c++) {
				var ch = row.charCodeAt(c), x = xOf(c);
				if (ch === GAP) {
					if (letters) { ctx.fillStyle = GAPC; ctx.fillText('-', x + cw / 2, y + RH / 2); }
					continue;
				}
				var same = diff && r !== this.ref && ch === ref.charCodeAt(c);
				if (same) {
					if (letters) { ctx.fillStyle = MUTED; ctx.fillText('.', x + cw / 2, y + RH / 2); }
					else { ctx.fillStyle = '#eceef2'; ctx.fillRect(x, y + 2, bw, RH - 4); }
					continue;
				}
				ctx.fillStyle = BG[ch] || '#d5d9df';
				ctx.fillRect(x, y + 1, letters ? cw - 0.5 : bw, RH - 2);
				if (letters) { ctx.fillStyle = FG; ctx.fillText(String.fromCharCode(ch), x + cw / 2, y + RH / 2 + 0.5); }
			}
		}
		// conservation: identical columns full, differing half
		var yc = top + R.length * RH;
		for (c = c0; c < c1; c++) {
			if (cls[c] === 2) continue;
			var hh = cls[c] === 0 ? RH - 6 : (RH - 6) / 2;
			ctx.fillStyle = cls[c] === 0 ? IDENT : DIFFER;
			ctx.fillRect(xOf(c), yc + RH - 3 - hh, Math.max(cw - (letters ? 1 : 0), 1), hh);
		}
		// the column asked for, and the one pointed at
		[[this.mark, MARK], [this.hoverCol, ACCENT]].forEach(function (m) {
			if (m[0] < c0 || m[0] >= c1) return;
			ctx.strokeStyle = m[1]; ctx.lineWidth = 1.5;
			ctx.strokeRect(xOf(m[0]) + 0.5, top - 1, Math.max(cw, 2) - 1, R.length * RH + 2);
		});
	};

	/* name, strand, and the position at the left edge */
	AlnView.prototype.drawLabels = function (ctx, c0) {
		var R = this.rows, L = this.LABEL, RH = this.ROWH, top = this.RULER, r, y;
		var yc = top + R.length * RH;
		ctx.textAlign = 'left';
		ctx.textBaseline = 'middle';
		for (r = 0; r < R.length; r++) {
			y = top + r * RH + RH / 2;
			ctx.font = (r === this.ref ? '600 ' : '') + '12.5px system-ui, sans-serif';
			ctx.fillStyle = FG;
			var name = R[r].name + ' ' + (R[r].plus ? '+' : '−');
			ctx.fillText(name, 8, y);
			var k = this.before(r, Math.min(c0, this.ncols - 1));
			var len = R[r].end - R[r].start + 1;
			var lab = this.label(r, this.posOf(r, Math.min(k, len - 1)));
			ctx.font = '11px ui-monospace, Menlo, Consolas, monospace';
			ctx.fillStyle = MUTED;
			ctx.textAlign = 'right';
			ctx.fillText(lab, L - 8, y);
			ctx.textAlign = 'left';
		}
		ctx.font = '11px system-ui, sans-serif';
		ctx.fillStyle = MUTED;
		ctx.fillText('conservation', 8, yc + RH / 2 + 1);
	};

	AlnView.prototype.point = function (px, py) {
		var c = Math.floor(this.colAt(px));
		if (px < this.LABEL || c < 0 || c >= this.ncols) {
			if (this.hoverCol !== -1) { this.hoverCol = -1; this.draw(); }
			this.tip.hidden = true;
			return;
		}
		if (c !== this.hoverCol) { this.hoverCol = c; this.drawRows(); }
		var lines = ['Column ' + fmt(c + 1) + ' of ' + fmt(this.ncols) + ['  identical', '  differs', '  one genome only'][this.cls[c]]];
		for (var r = 0; r < this.rows.length; r++) {
			var row = this.rows[r], ch = row.text.charAt(c), k = this.before(r, c);
			var where = ch === '-'
				? (k > 0 ? 'gap after ' + this.label(r, this.posOf(r, k - 1)) : 'gap before ' + this.label(r, this.posOf(r, 0)))
				: this.label(r, this.posOf(r, k));
			lines.push(row.name + '  ' + ch + '  ' + where + (row.plus ? '' : ' (−)'));
		}
		this.tip.textContent = lines.join('\n');
		this.tip.hidden = false;
		var tw = this.tip.offsetWidth, W = this.canvas.clientWidth;
		this.tip.style.left = Math.min(px + 14, W - tw - 4) + 'px';
		this.tip.style.top = (py + 16) + 'px';
	};

	AlnView.prototype.download = function () {
		var self = this, out = [];
		this.rows.forEach(function (row, r) {
			out.push('>' + row.name + ' ' + self.label(r, row.start) + '-' + self.label(r, row.end) + ' ' + (row.plus ? '+' : '-'));
			for (var i = 0; i < row.text.length; i += 80) out.push(row.text.slice(i, i + 80));
		});
		var url = URL.createObjectURL(new Blob([out.join('\n') + '\n'], { type: 'text/plain' }));
		var a = document.createElement('a');
		a.href = url; a.download = this.file;
		document.body.appendChild(a); a.click(); a.remove();
		setTimeout(function () { URL.revokeObjectURL(url); }, 1000);
	};

	root.AlnView = AlnView;
})(window);
