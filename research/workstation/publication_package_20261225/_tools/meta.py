#!/usr/bin/env python3
"""Extract title/abstract/keywords from a LaTeX source and write Zenodo metadata files."""
import json, re, sys, pathlib

def strip_tex(s):
    s = re.sub(r'%.*', '', s)
    s = re.sub(r'\\(emph|textit|textbf|texttt|mathrm|operatorname)\{([^{}]*)\}', r'\2', s)
    s = re.sub(r'\\cite(\[[^\]]*\])?\{[^}]*\}', '', s)
    s = re.sub(r'\\ref\{[^}]*\}', '', s)
    s = s.replace('~', ' ').replace('\\\\', ' ').replace("``", '"').replace("''", '"').replace('--', '–')
    s = re.sub(r'\s+', ' ', s)
    return s.strip()

def extract(tex):
    t = pathlib.Path(tex).read_text()
    m = re.search(r'\\title(\[[^\]]*\])?\{(.*?)\}\s*\n', t, re.S)
    title = strip_tex(m.group(2).replace('\\\\', ' ')) if m else ''
    a = re.search(r'\\begin\{abstract\}(.*?)\\end\{abstract\}', t, re.S)
    abstract = strip_tex(a.group(1)) if a else ''
    k = re.search(r'\\keywords\{(.*?)\}\s*\n', t, re.S)
    kw = [strip_tex(x) for x in k.group(1).split(',')] if k else []
    s = re.search(r'\\subjclass\[2020\]\{(.*?)\}', t, re.S)
    msc = strip_tex(s.group(1)) if s else ''
    return title, abstract, kw, msc

if __name__ == '__main__':
    tex, outdir, extra = sys.argv[1], pathlib.Path(sys.argv[2]), json.loads(sys.argv[3])
    title, abstract, kw, msc = extract(tex)
    title = extra.get('title', title); kw = extra.get('keywords', kw) or kw
    md = {
        "resource_type": "Publication / Preprint",
        "title": title,
        "publication_date": "DATE OF DEPOSIT (leave Zenodo's default = today)",
        "creators": [{"name": "Fu, Yutian", "affiliation": "UWCSEA Dover, Singapore", "orcid": "TT TO FILL IF AVAILABLE (else leave empty)"}],
        "description": abstract,
        "license": "Creative Commons Attribution 4.0 International (CC BY 4.0)",
        "keywords": kw + extra.get('more_keywords', []),
        "msc2020": msc,
        "language": "English",
        "version": extra.get('version', 'v1'),
        "publisher": "Zenodo",
        "files": extra['files'],
        "related_works": extra.get('related', []),
        "notes": extra.get('notes', ''),
    }
    outdir.mkdir(parents=True, exist_ok=True)
    (outdir / 'zenodo_metadata.json').write_text(json.dumps(md, indent=2, ensure_ascii=False) + '\n')
    L = [f"# Zenodo deposit: field by field\n", "Fill the Zenodo 'New upload' form exactly as below. Stop before **Publish**.\n"]
    L.append(f"| Zenodo field | Value |\n|---|---|")
    L.append(f"| Files (upload) | " + '<br>'.join(f"`{f}`" for f in md['files']) + " |")
    L.append("| Do you already have a DOI? | No → click **Get a DOI now!** (reserves a DOI; write it down for the cover letter) |")
    L.append(f"| Resource type | {md['resource_type']} |")
    L.append(f"| Title | {md['title']} |")
    L.append(f"| Publication date | today (Zenodo default) |")
    L.append(f"| Creators | Family name: Fu · Given name: Yutian · Affiliation: UWCSEA Dover, Singapore · ORCID: only if TT gives one · Role: (none / Author) |")
    L.append(f"| Description | the text in the block below (paste as plain text) |")
    L.append(f"| Licenses | {md['license']} (Zenodo default; keep it) |")
    L.append(f"| Keywords and subjects | " + '; '.join(md['keywords']) + (f"; MSC2020: {msc}" if msc else '') + " |")
    L.append(f"| Languages | English |")
    L.append(f"| Version | {md['version']} |")
    L.append(f"| Publisher | Zenodo (default) |")
    if md['related_works']:
        L.append("| Related works | " + '<br>'.join(md['related_works']) + " |")
    L.append("| Communities, Funding, Alternate identifiers, References | leave empty |")
    L.append("| Visibility / access | Public, files public |")
    L.append("\n## Description (paste this)\n\n```\n" + abstract + "\n```\n")
    if md['notes']: L.append("## Notes\n\n" + md['notes'] + "\n")
    (outdir / 'ZENODO_FIELDS.md').write_text('\n'.join(L) + '\n')
    print(title)
