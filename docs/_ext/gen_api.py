#!/usr/bin/env python3
# ================================
# FILE      : gen_api.py
# PURPOSE   : WRITE THE SOURCE-REFERENCE PAGES OF THE DOCUMENTATION FROM THE
#             C++ HEADERS. ONE PAGE PER MODULE FOLDER (include/cbs/<module>),
#             ONE SECTION PER HEADER: THE HEADER BANNER, THEN EVERY PUBLIC
#             DECLARATION WITH THE COMMENT WRITTEN ABOVE IT.
#             RUN BY conf.py ON EVERY BUILD, SO THE PAGES FOLLOW THE CODE.
# USAGE     : python3 gen_api.py INCLUDE_DIR SRC_DIR OUT_DIR
# ================================
import re
import sys
from pathlib import Path

MODULES = {
    'core': 'Core data structures',
    'preprocess': 'Pre-processing',
    'timestep': 'Time step',
    'assembly': 'Finite-element assembly',
    'solver': 'Solver and CBS steps',
    'linalg': 'Linear algebra',
    'boundary': 'Boundary conditions',
    'turbulence': 'Turbulence and wall models',
    'parallel': 'MPI parallel layer',
    'io': 'Input, output and monitoring',
    'utils': 'Utilities',
}
SKIP = re.compile(r'^\s*(#|namespace\b|using\b|template\s*<[^>]*>\s*$|friend\b|\}|\{|static_assert)')
ACCESS = re.compile(r'^\s*(public|private|protected)\s*:')


def banner(text):
    # FIRST // ================================ ... // ================================ BLOCK
    m = re.search(r'// =+\n(.*?)// =+', text, re.S)
    if not m:
        return ''
    lines = [re.sub(r'^\s*// ?', '', l) for l in m.group(1).splitlines()]
    while lines and lines[0].strip() in ('', 'CBS3D'):
        lines.pop(0)
    while lines and not lines[-1].strip():
        lines.pop()
    return '\n'.join(lines)


def strip_bodies(code):
    # REMOVE FUNCTION BODIES SO THAT ONLY DECLARATIONS REMAIN; KEEP CLASS BODIES
    out, i, n = [], 0, len(code)
    while i < n:
        c = code[i]
        if c == '{':
            head = ''.join(out).rsplit(';', 1)[-1].rsplit('}', 1)[-1]
            is_scope = re.search(r'\b(class|struct|union|enum|namespace)\b[^()]*$', head) is not None
            if is_scope:
                out.append(c)
                i += 1
                continue
            depth, j = 0, i
            while j < n:
                if code[j] == '{':
                    depth += 1
                elif code[j] == '}':
                    depth -= 1
                    if depth == 0:
                        break
                j += 1
            out.append(';')
            i = j + 1
            if i < n and code[i] == ';':
                i += 1
            continue
        out.append(c)
        i += 1
    return ''.join(out)


def declarations(text):
    body = text.split('// ================================', 2)[-1]
    body = re.sub(r'/\*.*?\*/', '', body, flags=re.S)
    body = strip_bodies(body)
    items, comment, stmt = [], [], []
    stack = []  # (KIND, ACCESS)
    pending_scope = None
    for raw in body.splitlines():
        line = raw.rstrip()
        s = line.strip()
        if not s:
            if not stmt:
                comment = []
            continue
        if s.startswith('//'):
            if not stmt:
                t = re.sub(r'^// ?', '', s)
                if not re.fullmatch(r'[-=]+', t.strip()):
                    comment.append(t)
            continue
        m = ACCESS.match(s)
        if m and stack:
            stack[-1] = (stack[-1][0], m.group(1))
            comment = []
            continue
        if s.startswith('}'):
            if stack:
                stack.pop()
            comment, stmt = [], []
            continue
        if not stmt and SKIP.match(s) and not s.startswith('template'):
            if s.startswith('namespace'):
                stack.append(('namespace', 'public'))
            comment = []
            continue
        code_part = re.sub(r'\s*//.*$', '', s)
        trailing = re.search(r'//\s*(.*)$', s)
        stmt.append(code_part)
        joined = ' '.join(stmt)
        if joined.endswith('{') or joined.endswith(';'):
            visible = all(a == 'public' for _, a in stack)
            decl = re.sub(r'\s+', ' ', joined.rstrip('{; ')).strip()
            kind = 'scope' if joined.endswith('{') else 'decl'
            if kind == 'scope':
                k = 'struct' if re.search(r'\b(struct|union)\b', decl) else (
                    'enum' if 'enum' in decl else 'class')
                if visible and k != 'enum' or (visible and k == 'enum'):
                    items.append((k, decl, comment[:]))
                stack.append((k, 'public' if k in ('struct', 'enum') else 'private'))
            elif visible and decl and not decl.startswith(('return', 'using')):
                note = comment[:] or ([trailing.group(1)] if trailing else [])
                items.append(('member', decl, note))
            comment, stmt = [], []
        elif SKIP.match(s) and len(stmt) == 1:
            stmt = []
    return items


def page(module, title, inc, src, out):
    headers = sorted((inc / module).glob('*.hpp'))
    lines = [f'# {title}', '', f'Headers in `include/cbs/{module}/`, sources in `src/{module}/`.',
             'This page is generated from the headers on every documentation build.', '']
    for h in headers:
        text = h.read_text(errors='replace')
        cpp = src / module / (h.stem + '.cpp')
        lines += [f'## {h.stem}', '']
        files = f'`include/cbs/{module}/{h.name}`'
        if cpp.exists():
            files += f' · `src/{module}/{cpp.name}`'
        lines += [files, '']
        b = banner(text)
        if b:
            lines += ['```text', b, '```', '']
        items = declarations(text)
        rows = items
        if not rows:
            continue
        table = []

        def flush():
            if table:
                lines.extend(['| Member | Description |', '|---|---|'] + table + [''])
                table.clear()

        for kind, decl, note in rows:
            is_data = kind == 'member' and '(' not in decl and 'operator' not in decl
            if is_data:
                text = ' '.join(n.strip() for n in note if n.strip()).replace('|', '\\|')
                table.append(f'| `{decl}` | {text} |')
                continue
            flush()
            if kind in ('class', 'struct', 'enum'):
                lines += [f'### `{decl}`', '']
                if note:
                    lines += ['```text', '\n'.join(note), '```', '']
            else:
                lines += ['```cpp', decl + ';', '```']
                if note:
                    lines += ['', '\n'.join('> ' + n if n else '>' for n in note)]
                lines += ['']
        flush()
    (out / f'{module}.md').write_text('\n'.join(lines) + '\n')


def main():
    inc, src, out = (Path(a) for a in sys.argv[1:4])
    out.mkdir(parents=True, exist_ok=True)
    toc = ['# Source reference', '',
           'Every module of the solver library, with each header\'s description and its public',
           'classes, functions and data members. The pages are generated from the headers in',
           '`include/cbs/`, so they always match the code.', '',
           '| Module | Folder | Contents |', '|---|---|---|']
    for m, t in MODULES.items():
        if not (inc / m).is_dir():
            continue
        page(m, t, inc, src, out)
        names = ', '.join(f'`{h.stem}`' for h in sorted((inc / m).glob('*.hpp')))
        toc.append(f'| [{t}]({m}.md) | `{m}/` | {names} |')
    toc += ['', '```{toctree}', ':hidden:', ''] + list(m for m in MODULES if (inc / m).is_dir()) + ['```', '']
    (out / 'index.md').write_text('\n'.join(toc))


if __name__ == '__main__':
    main()
