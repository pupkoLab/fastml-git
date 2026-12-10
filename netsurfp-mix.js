/* NetSurfP-3.0 CSV to FastML MIX weights, using a verified alignment consensus.
 * This does not submit to NetSurfP; user uses its published web interface.
 */
(function(root,factory){
  const api=factory();
  if(typeof module==='object'&&module.exports) module.exports=api;
  else root.NetSurfPMix=api;
})(typeof globalThis!=='undefined'?globalThis:this,function(){
'use strict';
const AA='ARNDCEQGHILKMFPSTWYV';
function parseFasta(text){
  const records=[];let item=null;
  for(const original of String(text).replace(/\r\n?/g,'\n').split('\n')){
    const line=original.trim();if(!line)continue;
    if(line.startsWith('>')){const header=line.slice(1).trim();if(!header)throw Error('Empty FASTA header');item={header,seq:''};records.push(item);}
    else {if(!item)throw Error('Invalid FASTA: sequence before header');if(/\s/.test(line))throw Error('Whitespace within sequence');item.seq+=line.toUpperCase();}
  }
  if(records.length<2)throw Error('Need at least two aligned FASTA sequences');
  const length=records[0].seq.length;
  if(!length||records.some(r=>r.seq.length!==length))throw Error('FASTA is not aligned: unequal sequence lengths');
  return {records,length};
}
function consensusFromMSA(fasta){
  const {records,length}=parseFasta(fasta);const positions=[];const consensus=[];
  for(let i=0;i<length;i++){
    const count=new Map();
    for(const r of records){const aa=r.seq[i];if(AA.includes(aa))count.set(aa,(count.get(aa)||0)+1);}
    if(count.size===0){positions.push(null);continue;}
    let best=null,max=-1;
    // Deterministic tie-breaking follows the original input sequence order.
    for(const [aa,n] of count)if(n>max){best=aa;max=n;}
    positions.push(consensus.length+1);consensus.push(best);
  }
  if(!consensus.length)throw Error('Alignment has no columns containing standard amino acids');
  return {consensus:consensus.join(''),positions,originalLength:length,
    predictedLength:consensus.length,missingColumns:positions.map((v,i)=>v===null?i+1:null).filter(v=>v!==null),
    fasta:`>fastml_consensus\n${consensus.join('')}\n`};
}
function parseCSV(text){
 const result=[];let row=[],value='',quoted=false;
 text=String(text).replace(/^\uFEFF/,'');
 for(let i=0;i<text.length;i++){
  const c=text[i];
  if(quoted){if(c==='"'&&text[i+1]==='"'){value+='"';i++;}else if(c==='"')quoted=false;else value+=c;}
  else if(c==='"')quoted=true;
  else if(c===','){row.push(value);value='';}
  else if(c==='\n'){row.push(value.replace(/\r$/,''));result.push(row);row=[];value='';}
  else value+=c;
 }
 if(quoted)throw Error('Malformed CSV: unterminated quote');
 if(value!==''||row.length){row.push(value.replace(/\r$/,''));result.push(row);}
 return result.filter(r=>r.some(s=>s.trim()));
}
function norm(s){return String(s).trim().toLowerCase().replace(/[^a-z0-9]+/g,'');}
function column(headers,choices){return headers.findIndex(h=>choices.includes(norm(h)));}
function convertCSV(csv,info,threshold=0.10){
 if(!(threshold>=0&&threshold<=1))throw Error('RSA cutoff must be between 0 and 1');
 const rows=parseCSV(csv);if(rows.length<2)throw Error('NetSurfP CSV is empty');
 const header=rows.shift();
 const rsaCol=column(header,['rsa','rsaisolated','relativesolventaccessibility','relativeaccessibility','relativesurfaceaccessibility']);
 const aaCol=column(header,['residue','res','aa','aminoacid','aminoacidtype','seq']);
 const posCol=column(header,['position','pos','residuenumber','resid','residueindex','residueposition','index','n']);
 const idCol=column(header,['id','seqid','sequenceid','sequencename','seqname','name','proteinid']);
 if(rsaCol<0)throw Error('No RSA column found in the CSV. Export NetSurfP-3.0 predictions as CSV (relative solvent accessibility), not ASA. Headers: '+header.join(', '));
 if(aaCol<0)throw Error('No residue/AA column found; refusing to map predictions without sequence identity validation. Headers: '+header.join(', '));
 let data=rows;
 if(idCol>=0){
   const values=[...new Set(rows.map(r=>(r[idCol]||'').trim()))];
   if(values.length>1){const matched=values.filter(v=>v==='fastml_consensus'||v.startsWith('fastml_consensus '));
      if(matched.length!==1)throw Error('NetSurfP CSV contains several proteins; submit only the generated fastml_consensus sequence');
      data=rows.filter(r=>matched.includes((r[idCol]||'').trim()));
   }
 }
 if(data.length!==info.predictedLength)throw Error(`NetSurfP CSV has ${data.length} residue rows; expected ${info.predictedLength}. Make sure you exported the same consensus FASTA.`);
 let sorted=[];
 if(posCol>=0){
   const used=new Set();
   for(const row of data){const p=Number(row[posCol]);if(!Number.isInteger(p)||p<1||p>info.predictedLength||used.has(p))throw Error('Invalid or duplicate NetSurfP residue position: '+row[posCol]);used.add(p);sorted[p-1]=row;}
   if(sorted.some(r=>!r))throw Error('Missing NetSurfP residue positions');
 }else sorted=data;
 const values=sorted.map((r,i)=>{
   const aa=String(r[aaCol]||'').trim().toUpperCase();
   if(aa!==info.consensus[i])throw Error(`Consensus mismatch at NetSurfP position ${i+1}: expected ${info.consensus[i]}, got ${aa}. Do not reuse predictions from a different alignment.`);
   const rsa=Number(r[rsaCol]);
   if(!Number.isFinite(rsa)||rsa<0||rsa>1.05)throw Error(`Invalid RSA at position ${i+1}: ${r[rsaCol]}. Expected fractional RSA (0 to 1), not percentage or ASA.`);
   return rsa;
 });
 let buried=0,exposed=0,neutral=0;
 const dataRows=info.positions.map(p=>{
   if(p===null){neutral++;return '0.5\t0.5';}
   if(values[p-1]<threshold){buried++;return '1\t0';}
   exposed++;return '0\t1';
 });
 const audit=['alignment_column\tnetsurfp_position\tresidue\trsa\tEX_BURIED\tEX_EXPOSED'];
 for(let i=0;i<info.positions.length;i++){
   const p=info.positions[i],pair=dataRows[i].split('\t');
   audit.push([i+1,p===null?'':p,p===null?'-':info.consensus[p-1],p===null?'':values[p-1],...pair].join('\t'));
 }
 return {weights:'EX_BURIED\tEX_EXPOSED\n'+dataRows.join('\n')+'\n',
   audit:audit.join('\n')+'\n',buried,exposed,neutral,threshold};
}
return {parseFasta,consensusFromMSA,convertCSV};
});
