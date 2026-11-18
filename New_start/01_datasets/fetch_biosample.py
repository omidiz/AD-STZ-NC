"""Fetch BioSample attributes (NCBI efetch) for the SAMN/SAMEA accessions of ENA run tables; write <project>.attr.tsv."""
import csv, sys, time, urllib.request, xml.etree.ElementTree as ET, os
d = sys.argv[1]
for f in sorted(os.listdir(d)):
    if not f.endswith('.tsv') or f.endswith('.attr.tsv'): continue
    rows = list(csv.DictReader(open(os.path.join(d, f)), delimiter='\t'))
    acc = sorted({r['sample_accession'] for r in rows if r['sample_accession'].startswith('SAM')})
    out = {}
    for i in range(0, len(acc), 150):
        url = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=biosample&id=' + ','.join(acc[i:i+150])
        for t in range(4):
            try:
                x = urllib.request.urlopen(url, timeout=90).read(); break
            except Exception as e:
                time.sleep(3 * (t + 1))
        root = ET.fromstring(x)
        for b in root.findall('BioSample'):
            a = {at.get('attribute_name'): (at.text or '') for at in b.iter('Attribute')}
            name = next((i.text for i in b.iter('Id') if i.get('db_label') == 'Sample name'), '')
            title = b.findtext('Description/Title') or ''
            out[b.get('accession')] = dict(name=name, title=title, attrs='; '.join(f'{k}={v}' for k, v in a.items()))
        time.sleep(0.4)
    with open(os.path.join(d, f[:-4] + '.attr.tsv'), 'w') as w:
        w.write('run\tsample\tname\ttitle\tattrs\tinstrument\tstrategy\n')
        for r in rows:
            o = out.get(r['sample_accession'], {})
            w.write('\t'.join([r['run_accession'], r['sample_accession'], o.get('name', r['sample_alias']), o.get('title', r['sample_title']),
                               o.get('attrs', ''), r['instrument_model'], r['library_strategy']]) + '\n')
    print(f, len(rows), 'attrs for', len(out))
