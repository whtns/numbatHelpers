# Lists roxygen @param entries that don't match a function's arguments.
# python3 data-raw/param_audit.py            -> report
# python3 data-raw/param_audit.py --drop     -> also delete @param lines for arguments that don't exist
import re, glob, sys, importlib.util
spec = importlib.util.spec_from_file_location('rs', 'data-raw/roxy_spec.py')
src = open('data-raw/roxy_spec.py').read().split('\ncheck = ')[0]
ns = {}; exec(src, ns)
split_args, signature = ns['split_args'], ns['signature']
drop = '--drop' in sys.argv
for f in sorted(glob.glob('R/*.R')):
    text = open(f).read(); L = text.split('\n'); changed = False
    for m in list(re.finditer(r'^`?([A-Za-z0-9_.]+)`?\s*(<-|=)\s*function\s*\(', text, re.M)):
        name = m.group(1)
        ln = text[:m.start()].count('\n')
        e = ln  # roxygen attaches across plain comments and blank lines
        while e > 0 and L[e-1] is not None and (L[e-1].strip() == '' or (L[e-1].lstrip().startswith('#') and not L[e-1].startswith("#'"))): e -= 1
        k = e
        while k > 0 and L[k-1] is not None and L[k-1].startswith("#'"): k -= 1
        if k == e: continue
        if any(re.match(r'^`?[A-Za-z0-9_.]+`?\s*(<-|=)', x or '') for x in L[e:ln]): continue
        block = L[k:e]
        if any('@rdname' in b or '@inheritParams' in b or '@noRd' in b for b in block): continue
        args = split_args(signature(text, m.start()))
        params = []
        for i, b in enumerate(block):
            mm = re.match(r"#' @param ([^ ]+)", b)
            if mm:
                for p in mm.group(1).split(','): params.append((p, k+i))
        pn = [p for p, _ in params]
        missing = [a for a in args if a not in pn]
        extra = [(p, i) for p, i in params if p not in args]
        if missing or extra:
            print(f'{f}:{ln+1} {name} MISSING={missing} EXTRA={[p for p,_ in extra]}')
        if drop and extra:
            for p, i in extra:
                # remove the @param line and its continuation lines
                L[i] = None; j = i + 1
                while j < e and L[j] is not None and re.match(r"#'\s{2,}\S", L[j]): L[j] = None; j += 1
            changed = True
    if changed:
        open(f, 'w').write('\n'.join(x for x in L if x is not None))
