/* Shared browser/Node alignment cleanup for FastML. */
(function(root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else root.FastMLAlignment = api;
})(typeof globalThis !== 'undefined' ? globalThis : this, function() {
  'use strict';

  function parseFasta(text) {
    if (typeof text !== 'string') throw new TypeError('MSA must be FASTA text');
    const records = [];
    let current = null;
    for (const raw of text.replace(/\r\n?/g, '\n').split('\n')) {
      const line = raw.trim();
      if (!line) continue;
      if (line.startsWith('>')) {
        const name = line.slice(1).trim();
        if (!name) throw new Error('Empty FASTA identifier');
        current = {header: name, sequence: ''};
        records.push(current);
      } else {
        if (!current) throw new Error('FASTA sequence found before first header');
        if (/\s/.test(line)) throw new Error('Whitespace inside a FASTA sequence');
        current.sequence += line;
      }
    }
    if (!records.length) throw new Error('No sequences found in FASTA');
    if (records.some(x => !x.sequence)) throw new Error('FASTA contains an empty sequence');
    return records;
  }

  function removeAllGapColumns(fasta) {
    const records = parseFasta(fasta);
    const originalLength = records[0].sequence.length;
    if (records.some(record => record.sequence.length !== originalLength))
      throw new Error('Alignment sequences have different lengths. Align the sequences before removing all-gap columns.');
    const keep = [];
    const removedColumns = [];
    for (let j=0; j<originalLength; j++) {
      // Only '-' is treated as a gap; letters and other symbols remain unchanged.
      if (records.every(record => record.sequence[j] === '-')) removedColumns.push(j+1);
      else keep.push(j);
    }
    if (!keep.length) throw new Error('MSA contains only all-gap columns');
    const changed = removedColumns.length > 0;
    const cleaned = changed ? records.map(record =>
      `>${record.header}\n${keep.map(j => record.sequence[j]).join('')}`
    ).join('\n')+'\n' : fasta;
    return {fasta: cleaned, originalLength, cleanedLength: keep.length,
      removedColumns, removedCount: removedColumns.length};
  }

  function cleanMixWeights(weightText, cleaned) {
    if (typeof weightText !== 'string') throw new TypeError('MIX weights must be text');
    const lines = weightText.trim().split(/\r?\n/);
    if (lines[0].trim() !== 'EX_BURIED\tEX_EXPOSED' &&
        lines[0].trim().replace(/\s+/g, ' ') !== 'EX_BURIED EX_EXPOSED')
      throw new Error('Unexpected MIX weight.txt header');
    const rows = lines.slice(1).filter(line => line.trim());
    if (rows.length === cleaned.cleanedLength) return weightText;
    if (rows.length !== cleaned.originalLength) {
      throw new Error(`MIX weight rows (${rows.length}) do not match the input alignment (${cleaned.originalLength}) or cleaned alignment (${cleaned.cleanedLength}).`);
    }
    const excluded = new Set(cleaned.removedColumns);
    return lines[0]+'\n'+rows.filter((row, i) => !excluded.has(i+1)).join('\n')+'\n';
  }

  return {parseFasta, removeAllGapColumns, cleanMixWeights};
});
