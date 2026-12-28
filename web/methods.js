// The dates belong to method references, independent of the data cutoff.
// A local control has no separate paper for the exact configuration tested.
const methods = {
  Mobile:    {name:'Spring layout (ours)', year:2006, source:'Cho, master’s thesis (2006)'},
  PPI:       {name:'PPI springs', year:1984, source:'Eades, A heuristic for graph drawing (1984)'},
  NoIPI:     {name:'Spring layout without IPI', year:2026, control:true, source:'Control in this study · remove IPI-only annotations'},
  Ontology:  {name:'GO springs', year:2026, control:true, source:'Control in this study · annotation springs only'},
  JaccardGO: {name:'GO overlap', year:2026, control:true, source:'Control in this study · Jaccard overlap of direct GO terms'},
  GAE:       {name:'GAE', year:2016, source:'Kipf and Welling, graph autoencoder (2016)'},
  GAE_GO:    {name:'GAE + GO', year:2016, source:'Kipf and Welling (2016) with GO features in this study'},
  L3N:       {name:'L3N′', year:2023, source:'Yuen and Jansson, BMC Bioinformatics (2023)'},
  NCN:       {name:'NCN', year:2024, source:'Wang, Yang and Zhang, ICLR (2024)'},
  CN:        {name:'Common neighbors', year:2003, source:'Liben-Nowell and Kleinberg, CIKM (2003)'},
  LR:        {name:'Structural LR', year:2026, source:'Structural features adapted from BioGraphBench-PPI (2026)'}
};
const names = Object.fromEntries(Object.entries(methods).map(([id, m]) => [id, m.name]));
function methodYear(id) {
  const m = methods[id];
  return '<span class="ref-year" title="' + m.source + '">' + m.year + (m.control ? '<sup>*</sup>' : '') + '</span>';
}
function methodOption(id) {
  const m = methods[id];
  return '<option value="' + id + '">' + m.name + ' (' + m.year + (m.control ? ', control' : '') + ')</option>';
}

const paperLinks = __PAPERS__
function methodLink(id) {
  const m = methods[id]
  if (m.control) {
    return '<button type="button" class="method-link control-link" aria-haspopup="dialog" onclick="explainControl(\''+id+'\')" title="View study control">'+m.name+'</button>'
  }
  const description = id==='Mobile' ? 'Related SPIE paper (2007)' : m.source
  return '<a class="method-link paper-link" href="'+paperLinks[id]+'" target="_blank" rel="noopener noreferrer" title="'+description+' · opens in a new tab">'+m.name+'</a>'
}
function explainControl(id) {
  if (!methods[id]?.control) return
  document.getElementById('controlText').innerHTML=document.getElementById('ref-'+id).innerHTML
  document.getElementById('controlNote').showModal()
}
