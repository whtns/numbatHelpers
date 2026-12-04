# Make R/ code ASCII-only for R CMD check. Non-ASCII inside string literals becomes a
# \uXXXX escape (same string at run time); in comments it becomes an ASCII stand-in.
# Usage: python3 data-raw/ascii_fix.py R/file.R ...
import sys
ASCII = {'—': '--', '–': '-', '→': '->', '·': '-', '×': 'x',
         '≤': '<=', '≥': '>=', '…': '...', '−': '-'}

def fix_line(line):
    out, quote, comment, i = [], None, False, 0
    while i < len(line):
        c = line[i]
        if comment:
            out.append(ASCII.get(c, c) if ord(c) > 127 else c)
            if ord(c) > 127 and c not in ASCII:
                raise SystemExit('no ASCII stand-in for %r in comment: %s' % (c, line))
        elif quote:
            if c == '\\':
                out.append(line[i:i+2]); i += 2; continue
            if c == quote: quote = None
            out.append('\\u%04X' % ord(c) if ord(c) > 127 else c)
        else:
            if c in '"\'`': quote = c
            elif c == '#': comment = True
            if ord(c) > 127:
                raise SystemExit('non-ASCII outside string/comment: ' + line)
            out.append(c)
        i += 1
    return ''.join(out)

for f in sys.argv[1:]:
    lines = open(f, encoding='utf-8').read().split('\n')
    new = [fix_line(l) if any(ord(c) > 127 for c in l) else l for l in lines]
    n = sum(a != b for a, b in zip(lines, new))
    open(f, 'w', encoding='utf-8').write('\n'.join(new))
    print(f, n, 'lines')
