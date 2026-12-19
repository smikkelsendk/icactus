/* lcbview.js: the LCBs of an XMFA as Mauve draws them: one track per
 * genome, one colour per LCB, forward blocks above the line and reverse
 * ones below, each LCB's blocks joined from track to track. Zoom with the
 * wheel, move by dragging, double-click to reset; pointing at a block shows
 * its coordinates, clicking it calls onSelect (which shows its alignment). */
(function (root) {
	'use strict';

	/* { files: [file name per #SequenceN], lcbs: [{ rows: [{ g, start, end, plus, s0, s1 }] }] }
	 * (coordinates 1-based, inclusive; a row's aligned sequence is
	 * text.slice(s0, s1) without its line ends: see xmfaRow) */
	function parseXmfa(text) {
		var files = [], lcbs = [], rows = [], cur = null, pos = 0, n = text.length;
		while (pos < n) {
			var e = text.indexOf('\n', pos);
			if (e < 0) e = n;
			var c = text.charCodeAt(pos);
			if (c === 35) { // #
				var m = /^#Sequence(\d+)File\t(.*)$/.exec(text.slice(pos, e));
				if (m) files[+m[1] - 1] = m[2].trim();
			} else if (c === 62 || c === 61) { // > or =
				if (cur) cur.s1 = pos;
				cur = null;
				if (c === 62) {
					var h = /^>\s*(\d+):(\d+)-(\d+)\s+([+-])/.exec(text.slice(pos, e));
					if (h && +h[2] > 0) {
						cur = { g: +h[1] - 1, start: +h[2], end: +h[3], plus: h[4] === '+', s0: e + 1, s1: n };
						rows.push(cur);
					}
				} else {
					if (rows.length) lcbs.push({ rows: rows });
					rows = [];
				}
			}
			pos = e + 1;
		}
		if (rows.length) lcbs.push({ rows: rows });
		return { files: files, lcbs: lcbs };
	}

	function xmfaRow(text, row) { return text.slice(row.s0, row.s1).replace(/\s+/g, ''); }

	function colour(i, alpha) {
		return 'hsla(' + ((i * 137.508) % 360).toFixed(1) + ',62%,' + (i % 2 ? 44 : 54) + '%,' + alpha + ')';
	}

	function fmt(n) { return n.toLocaleString('en-US'); }

	function LcbView(canvas, tooltip) {
		this.canvas = canvas;
		this.tip = tooltip;
		this.genomes = [];
		this.lcbs = [];
		this.v0 = 0; this.v1 = 1;
		this.hover = -1;
		this.selected = -1;
		this.onSelect = null; // function (lcb index, track, genome position)
		var self = this, drag = null, moved = false;
		canvas.addEventListener('wheel', function (e) {
			if (!self.genomes.length) return;
			e.preventDefault();
			var f = self.frac(e.offsetX), span = self.v1 - self.v0;
			var ns = Math.min(1, Math.max(1e-5, span * Math.pow(1.0015, e.deltaY)));
			self.v0 = f - (f - self.v0) * ns / span;
			self.v1 = self.v0 + ns;
			self.clamp(); self.draw();
		}, { passive: false });
		canvas.addEventListener('mousedown', function (e) {
			drag = { x: e.clientX, v0: self.v0 };
			moved = false;
			canvas.classList.add('dragging');
		});
		window.addEventListener('mouseup', function () { drag = null; canvas.classList.remove('dragging'); });
		window.addEventListener('mousemove', function (e) {
			if (!drag) return;
			if (Math.abs(e.clientX - drag.x) > 3) moved = true;
			if (!moved) return;
			var span = self.v1 - self.v0;
			self.v0 = drag.v0 - (e.clientX - drag.x) / self.plotW() * span;
			self.v1 = self.v0 + span;
			self.clamp(); self.draw();
		});
		canvas.addEventListener('mousemove', function (e) { if (!drag) self.point(e.offsetX, e.offsetY); });
		canvas.addEventListener('mouseleave', function () { self.hover = -1; self.tip.hidden = true; self.draw(); });
		canvas.addEventListener('dblclick', function () { self.v0 = 0; self.v1 = 1; self.draw(); });
		canvas.addEventListener('click', function (e) {
			if (moved) return;
			var h = self.hit(e.offsetX, e.offsetY);
			if (!h) return;
			self.selected = h.lcb;
			self.draw();
			if (self.onSelect) self.onSelect(h.lcb, h.row.g, h.pos);
		});
		window.addEventListener('resize', function () { self.draw(); });
	}

	LcbView.prototype.LABEL = 140;
	LcbView.prototype.TRACK = 66;
	LcbView.prototype.BOX = 18;
	LcbView.prototype.TOP = 14;

	/* genomes: [{ name, length }] in track order; lcbs: [{ rows: [{ g, start, end, plus }] }]
	 * (g indexes genomes) */
	LcbView.prototype.set = function (genomes, lcbs) {
		this.genomes = genomes;
		this.lcbs = lcbs;
		this.v0 = 0; this.v1 = 1; this.hover = -1; this.selected = -1;
		this.draw();
	};
	LcbView.prototype.plotW = function () { return Math.max(50, this.canvas.clientWidth - this.LABEL - 14); };
	LcbView.prototype.frac = function (x) { return this.v0 + (x - this.LABEL) / this.plotW() * (this.v1 - this.v0); };
	LcbView.prototype.clamp = function () {
		var s = this.v1 - this.v0;
		if (this.v0 < 0) { this.v0 = 0; this.v1 = s; }
		if (this.v1 > 1) { this.v1 = 1; this.v0 = 1 - s; }
	};
	LcbView.prototype.x = function (g, pos) {
		return this.LABEL + ((pos / this.genomes[g].length) - this.v0) / (this.v1 - this.v0) * this.plotW();
	};
	LcbView.prototype.mid = function (t) { return this.TOP + t * this.TRACK + this.TRACK / 2; };

	LcbView.prototype.draw = function () {
		var c = this.canvas, n = this.genomes.length;
		var dpr = window.devicePixelRatio || 1;
		var w = c.clientWidth, h = this.TOP * 2 + n * this.TRACK;
		c.style.height = h + 'px';
		c.width = Math.round(w * dpr); c.height = Math.round(h * dpr);
		var ctx = c.getContext('2d');
		ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
		ctx.clearRect(0, 0, w, h);
		if (!n) return;
		ctx.fillStyle = '#f6f7fa'; // the names, as in CMAFFT Web's viewer
		ctx.fillRect(0, 0, this.LABEL - 6, h);
		ctx.fillStyle = '#dde2ec';
		ctx.fillRect(this.LABEL - 6, 0, 1, h);
		var L = this.LABEL, R = L + this.plotW(), self = this, B = this.BOX;
		ctx.save();
		ctx.beginPath(); ctx.rect(L, 0, R - L, h); ctx.clip();
		// links between consecutive tracks
		this.lcbs.forEach(function (lcb, i) {
			var by = {};
			lcb.rows.forEach(function (r) { by[r.g] = r; });
			var faded = self.lit() >= 0 && self.lit() !== i;
			ctx.strokeStyle = colour(i, faded ? 0.08 : 0.45);
			ctx.lineWidth = self.lit() === i ? 2 : 1;
			var prev = null;
			for (var g = 0; g < n; g++) {
				var r = by[g];
				if (!r) continue;
				var xm = (self.x(g, r.start - 1) + self.x(g, r.end)) / 2;
				if (prev) {
					ctx.beginPath(); ctx.moveTo(prev.x, prev.y); ctx.lineTo(xm, r.plus ? self.mid(g) - B : self.mid(g)); ctx.stroke();
				}
				prev = { x: xm, y: r.plus ? self.mid(g) : self.mid(g) + B };
			}
		});
		// blocks
		this.lcbs.forEach(function (lcb, i) {
			var faded = self.lit() >= 0 && self.lit() !== i;
			ctx.fillStyle = colour(i, faded ? 0.25 : 0.9);
			lcb.rows.forEach(function (r) {
				var x0 = self.x(r.g, r.start - 1), x1 = self.x(r.g, r.end);
				if (x1 < L || x0 > R) return;
				var y = r.plus ? self.mid(r.g) - B : self.mid(r.g);
				ctx.fillRect(x0, y, Math.max(1, x1 - x0), B);
			});
		});
		ctx.restore();
		// tracks: line, ends, labels
		ctx.font = '13px system-ui, sans-serif';
		ctx.textBaseline = 'middle';
		for (var g = 0; g < n; g++) {
			var y = this.mid(g), x0 = Math.max(L, this.x(g, 0)), x1 = Math.min(R, this.x(g, this.genomes[g].length));
			ctx.strokeStyle = '#a6adba'; ctx.lineWidth = 1;
			ctx.beginPath(); ctx.moveTo(x0, y + 0.5); ctx.lineTo(x1, y + 0.5); ctx.stroke();
			ctx.fillStyle = '#1c2433';
			ctx.fillText(this.genomes[g].name, 8, y - 7);
			ctx.fillStyle = '#6b7587';
			ctx.font = '11.5px system-ui, sans-serif';
			var a = Math.round(this.v0 * this.genomes[g].length), b = Math.round(this.v1 * this.genomes[g].length);
			ctx.fillText(this.v0 === 0 && this.v1 === 1 ? fmt(this.genomes[g].length) + ' bp' : fmt(a) + '–' + fmt(b), 8, y + 9);
			ctx.font = '13px system-ui, sans-serif';
		}
	};

	LcbView.prototype.lit = function () { return this.hover >= 0 ? this.hover : this.selected; };

	/* the block at (px, py): { lcb, row, pos (the genome position under px) } or null */
	LcbView.prototype.hit = function (px, py) {
		var n = this.genomes.length, hit = -1, row = null, B = this.BOX;
		var t = Math.floor((py - this.TOP) / this.TRACK);
		if (px >= this.LABEL && t >= 0 && t < n) {
			var y = this.mid(t);
			var plus = py >= y - B && py < y, minus = py >= y && py < y + B;
			if (plus || minus) {
				for (var i = 0; i < this.lcbs.length && hit < 0; i++) {
					var rs = this.lcbs[i].rows;
					for (var j = 0; j < rs.length; j++) {
						var r = rs[j];
						if (r.g !== t || r.plus !== plus) continue;
						var x0 = this.x(t, r.start - 1), x1 = Math.max(x0 + 2, this.x(t, r.end));
						if (px >= x0 - 1 && px <= x1 + 1) { hit = i; row = r; break; }
					}
				}
			}
		}
		if (hit < 0) return null;
		var len = this.genomes[row.g].length;
		var pos = Math.round(this.frac(px) * len);
		return { lcb: hit, row: row, pos: Math.min(row.end, Math.max(row.start, pos)) };
	};

	LcbView.prototype.point = function (px, py) {
		var h = this.hit(px, py), hit = h ? h.lcb : -1, row = h ? h.row : null;
		if (hit !== this.hover) { this.hover = hit; this.draw(); }
		if (hit < 0) { this.tip.hidden = true; this.canvas.style.cursor = ''; return; }
		this.canvas.style.cursor = 'pointer';
		var self = this, lcb = this.lcbs[hit];
		var lines = ['LCB ' + (hit + 1) + ' of ' + this.lcbs.length + ', in ' + lcb.rows.length + ' genomes'];
		lcb.rows.slice().sort(function (a, b) { return a.g - b.g; }).forEach(function (r) {
			lines.push((r === row ? '▸ ' : '  ') + self.genomes[r.g].name + '  ' + fmt(r.start) + '–' + fmt(r.end) +
				' ' + (r.plus ? '+' : '−') + '  (' + fmt(r.end - r.start + 1) + ' bp)');
		});
		lines.push('Click for the alignment');
		this.tip.textContent = lines.join('\n');
		this.tip.hidden = false;
		var wrapW = this.canvas.clientWidth, tw = this.tip.offsetWidth;
		this.tip.style.left = Math.min(px + 14, wrapW - tw - 4) + 'px';
		this.tip.style.top = (py + 16) + 'px';
	};

	root.LcbView = LcbView;
	root.parseXmfa = parseXmfa;
	root.xmfaRow = xmfaRow;
})(window);
