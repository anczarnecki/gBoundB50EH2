"""The part of Andrzej's ac.bib that gBoundB50EH2.pdf cites, for the laptop without Dropbox (mubasher).

    python3 report/bib/subset.py build/gBoundB50EH2.aux <ac.bib> <andrzej.bst> report/bib

sh build.sh runs it on the first laptop after every build of the report, so report/bib/ac.bib always holds the
entries that the report cites. It writes only when something changed, and then prints one line: commit
report/bib/ with gBoundB50EH2.pdf. The private fields (annote, BibDesk's file links) are left out; BibTeX does not
read them, so the .bbl is the same as with the full ac.bib (checked 24 Nov 2026).
"""
import re
import shutil
import sys

DROP = re.compile(r'annote|bdsk-file-\d+$', re.I)
HEADER = ("The entries of ac.bib that gBoundB50EH2.pdf cites, for the laptop without Dropbox.\n"
          "Written by report/bib/subset.py, which sh build.sh runs on the first laptop: do not edit by hand.\n\n")


def entries(text):
    """{key: (type, [(field, value)])} for every entry of a BibDesk file (values keep their braces)."""
    out = {}
    for m in re.finditer(r'@(\w+)\s*\{\s*([^,\s]+)\s*,', text):
        typ, key, i = m.group(1), m.group(2), m.end()
        if typ.lower() in ('comment', 'string', 'preamble'):
            continue
        fields = []
        while True:
            m2 = re.compile(r'\s*([\w-]+)\s*=\s*').match(text, i)
            if not m2:
                break
            name, i = m2.group(1), m2.end()
            if text[i] in '{"':
                close, depth, j = ('}' if text[i] == '{' else '"'), 0, i
                while True:
                    c = text[j]
                    if c == '{':
                        depth += 1
                    elif c == '}':
                        depth -= 1
                    if (close == '}' and depth == 0) or (close == '"' and c == '"' and j > i and depth == 0):
                        break
                    j += 1
                value, i = text[i:j + 1], j + 1
            else:
                m3 = re.compile(r'[^,}\s]+').match(text, i)
                value, i = m3.group(0), m3.end()
            fields.append((name, value))
            m4 = re.compile(r'\s*,').match(text, i)
            if not m4:
                break
            i = m4.end()
        out[key] = (typ, fields)
    return out


def main(aux, acbib, bst, outdir):
    keys = set()
    for line in open(aux, encoding='utf-8', errors='replace'):
        if line.startswith('\\citation{'):
            keys.update(k.strip() for k in line[len('\\citation{'):].rstrip().rstrip('}').split(','))
    keys.discard('*')
    db = entries(open(acbib, encoding='utf-8', errors='replace').read())
    missing = sorted(k for k in keys if k not in db)
    for k in list(keys):                      # a crossref'd parent entry goes along
        for name, value in db.get(k, ('', []))[1]:
            if name.lower() == 'crossref':
                keys.add(value.strip('{}"'))
    body = []
    for k in sorted(keys):
        if k in db:
            typ, fields = db[k]
            kept = [f'\t{n} = {v}' for n, v in fields if not DROP.match(n)]
            body.append(f'@{typ}{{{k},\n' + ',\n'.join(kept) + '}\n')
    new = HEADER + '\n'.join(body)
    target = f'{outdir}/ac.bib'
    try:
        old = open(target, encoding='utf-8').read()
    except FileNotFoundError:
        old = None
    changed = []
    if new != old:
        open(target, 'w', encoding='utf-8').write(new)
        changed.append(f'ac.bib ({len(body)} entries)')
    try:
        same = open(bst, 'rb').read() == open(f'{outdir}/andrzej.bst', 'rb').read()
    except FileNotFoundError:
        same = False
    if not same:
        shutil.copyfile(bst, f'{outdir}/andrzej.bst')
        changed.append('andrzej.bst')
    if changed:
        print(f'report/bib/ updated ({", ".join(changed)}): commit it with gBoundB50EH2.pdf')
    if missing:
        print('not in ac.bib: ' + ' '.join(missing))


if __name__ == '__main__':
    main(*sys.argv[1:5])
