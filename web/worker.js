/* worker.js: one icactus run off the page's thread.
 *
 * The page starts one worker per run and terminates it afterwards (which
 * also stops icactus's own thread workers), so Cancel is immediate.
 *
 * in:  { args: [...], files: { name: Uint8Array }, threads }
 * out: { type: 'stderr', text }
 *      { type: 'done', code, files: { name: Uint8Array } }
 *      { type: 'error', message } */
'use strict';

/* icactus's thread workers are started from the script that loaded it,
 * which here is this file, under the names "em-pthread-1", "em-pthread-2",
 * ...: such a worker only needs icactus.js, which starts the thread by
 * itself. */
if (/^em-pthread/.test(self.name)) importScripts('icactus.js');
else self.onmessage = function (ev) {
	var job = ev.data;
	try {
		importScripts('runner.js', 'icactus.js');
	} catch (e) {
		self.postMessage({ type: 'error', message: 'Could not load icactus.js: ' + e.message });
		return;
	}
	var base = new URL('.', self.location.href).href;
	IcactusRunner.run({
		factory: self.createIcactus,
		args: job.args,
		files: job.files,
		threads: job.threads,
		onStderr: function (text) { self.postMessage({ type: 'stderr', text: text }); },
		moduleArgs: { locateFile: function (p) { return base + p; } },
	}).then(function (r) {
		var keep = {}, transfer = [];
		Object.keys(r.files).forEach(function (n) {
			if (n.indexOf('/') >= 0) return; // the work directory, if kept
			keep[n] = r.files[n];
			transfer.push(r.files[n].buffer);
		});
		self.postMessage({ type: 'done', code: r.code, files: keep }, transfer);
	}, function (e) {
		var msg = String(e && e.message || e);
		if (/memory|allocat|OOM/i.test(msg)) msg += ' (the browser ran out of memory for this input: try fewer threads)';
		self.postMessage({ type: 'error', message: msg });
	});
};
