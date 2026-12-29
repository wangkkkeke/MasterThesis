import os, re

def find_kz_dir():
    base = "D:\\WK"
    for d in os.listdir(base):
        p = os.path.join(base, d, "MasterThesis", "01_KnowledgeBase", "GroupPapers")
        if os.path.exists(p):
            for sd in os.listdir(p):
                kz = os.path.join(p, sd)
                if len([f for f in os.listdir(kz) if f.endswith(".txt")]) > 10:
                    return kz
    return None

def extract_zh(content):
    idx = -1
    for pat in ['\u6458\u8981', '\u6458  \u8981', '\u6458    \u8981']:
        i = content.find(pat)
        if i != -1:
            idx = i
            break
    if idx == -1:
        return ''
    chunk = content[idx:idx+1500]
    lines = chunk.split('\n')
    result = []
    for line in lines[1:]:
        s = line.strip()
        if s.startswith('---') or s.startswith('\u5173\u952e\u8bcd') or s.startswith('Abstract') or s.startswith('ABSTRACT'):
            break
        result.append(s)
    return ' '.join(result).strip()[:800]

def extract_en(content):
    idx = content.find('Abstract')
    if idx == -1:
        return ''
    chunk = content[idx:idx+1500]
    lines = chunk.split('\n')
    result = []
    started = False
    for line in lines:
        s = line.strip()
        if not started:
            if 'Abstract' in s:
                started = True
            continue
        if s.startswith('Key') or s.startswith('---') or s.startswith('\u5173\u952e\u8bcd'):
            break
        result.append(s)
    return ' '.join(result).strip()[:600]

def extract_kw(content):
    idx = content.find('\u5173\u952e\u8bcd')
    if idx == -1:
        return ''
    return content[idx:idx+200].split('\n')[0][3:].lstrip('\uff1a:').strip()[:100]

def parse_fn(fname):
    base = fname.replace('.txt','')
    parts = base.split('-', 2)
    return (parts[0] if parts else ''), (parts[1] if len(parts)>1 else ''), (parts[2] if len(parts)>2 else base)

kz = find_kz_dir()
txts = sorted([f for f in os.listdir(kz) if f.endswith('.txt')])
print(f"Processing {len(txts)} papers in {kz}")

results = []
for i, fn in enumerate(txts, 1):
    y, a, t = parse_fn(fn)
    with open(os.path.join(kz, fn), 'r', encoding='utf-8', errors='replace') as f:
        c = f.read()
    zh = extract_zh(c)
    en = extract_en(c)
    kw = extract_kw(c)
    results.append({'i':i,'y':y,'a':a,'t':t,'zh':zh,'en':en,'kw':kw,'sz':len(c)})
    print(f"[{i:02d}] {y}-{a}: zh={len(zh)} en={len(en)} kw={len(kw)}")

lines = ['# \u8bfe\u9898\u7ec4\u8bba\u6587\u6458\u8981\u6c47\u603b', f'\u5171 {len(results)} \u7bc7\n\n---']
for r in results:
    lines.append(f"\n## [{r['i']}] {r['y']} | {r['a']}\n\n**\u9898\u76ee**: {r['t'][:80]}\n")
    if r['zh']:
        lines.append(f"**\u6458\u8981**: {r['zh']}\n")
    if r['en']:
        lines.append(f"**Abstract**: {r['en']}\n")
    if r['kw']:
        lines.append(f"**\u5173\u952e\u8bcd**: {r['kw']}\n")
    lines.append(f"*\u5b57\u6570: {r['sz']}*\n\n---")

out = os.path.join(kz, '_group_papers_summary.md')
with open(out, 'w', encoding='utf-8') as f:
    f.write('\n'.join(lines))
print(f"\nSaved: {out}")
