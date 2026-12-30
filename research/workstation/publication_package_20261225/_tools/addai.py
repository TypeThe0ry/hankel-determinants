import json,re,pathlib,sys
aiu=("AI use: the statements, proofs, programs and text were produced by Claude models (Anthropic) through Claude Code "
     "under the direction of the author, and checked by further independent instances of the same model acting as referees; "
     "the paper has not been read by a human referee. The author is responsible for the content. "
     "Full statement in the section 'Use of AI tools' of the paper.")
for b in sys.argv[1:]:
    p=pathlib.Path(b)/'zenodo'
    j=json.loads((p/'zenodo_metadata.json').read_text()); j['description']+='\n\n'+aiu
    (p/'zenodo_metadata.json').write_text(json.dumps(j,indent=2,ensure_ascii=False)+'\n')
    f=(p/'ZENODO_FIELDS.md').read_text()
    i=f.index('## Description (paste this)'); k=f.index('\n```\n',i+40)
    f=f[:k]+'\n\n'+aiu+f[k:]
    (p/'ZENODO_FIELDS.md').write_text(f)
    print(b,'|',j['title'],'|',j['keywords'],'|',j['msc2020']); print(j['description'][:250],'\n')
