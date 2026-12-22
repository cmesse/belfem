#!/usr/bin/env python3
"""check_comments.py — block commits whose added source comments carry history or provenance.

The per-commit gate of doc/commenting_guidelines.md §13. Only the comment text of added lines is checked: each
changed file is lexed once, so string literals, preprocessor lines and compiler directives never count.

    scripts/check_comments.py [paths ...]           working tree against HEAD; a named source file
                                                    that git does not list is read in full
    scripts/check_comments.py --staged [paths ...]  index against HEAD (the pre-commit hook)
    scripts/check_comments.py --rev A[..B] [paths ...]  A..B (default B: HEAD), read at B
    scripts/check_comments.py --self-test
    scripts/check_comments.py --install-hook | --uninstall-hook

Exit 0: no block (warnings may be printed); 1: at least one block; 2: usage or git error.
"""
import argparse
import os
import re
import subprocess
import sys
import tempfile

DEFAULT_PATHS = ['src', 'tests', 'examples', 'config', 'CMakeLists.txt']
HOOK_MARKER = 'belfem-comment-check'

# history and provenance: a hit blocks
BLOCK = [
    ('AI tool', re.compile(r'(?i)\b(codex|grok|claude|gemini|copilot|chatgpt)\b|\bGPT-[0-9]|\b[Jj]ury\b')),
    ('round label', re.compile(r'\b[Rr]ound [0-9]+\b')),
    ('register ID', re.compile(r'\b(DR|INC|L)-[0-9]+\b')),
    ('tmp/ path', re.compile(r'(?<![/\w.])(\.{1,2}/)*tmp/')),
    ('devlog reference', re.compile(r'\bdevlogs?\b|\bdl20[0-9]{6}')),
    ('todo reference', re.compile(r'\btodo/')),
    ('plan label', re.compile(r'^\s*[RFD][0-9]+[a-z]?:')),
    ('mutation note', re.compile(r'\b[Mm]utation:')),
    ('date', re.compile(r'\b20[0-9]{2}[-/](0[1-9]|1[0-2])([-/][0-3][0-9])?\b(?![-/]?[0-9])')),
    ('fix history', re.compile(r'(?i)\b(before|after) the fix\b')),
]

# wording that is usually history but has other uses: a hit warns
WARN = [
    ('history wording', re.compile(r'\b[Pp]reviously\b|\b(we|it|this|that|they|code) used to\b|\b[Nn]o longer\b'
                                   r'|\b[Ww]as (changed|removed|replaced|renamed)\b|\b[Rr]egression (for|test for)\b'
                                   r'|\b[Ff]ormerly\b')),
    ('reviewer', re.compile(r'\b[Rr]eviewers?\b')),
    ('short date', re.compile(r'\b[0-9]{1,2}/[0-9]{1,2}/[0-9]{2}\b')),
]

# an owned TODO naming its task file is allowed (guidelines §7); the path may sit on a later line of the block
OWNED_TODO = re.compile(r'\bTODO\(')
CITATION = re.compile(r'\b[A-Z][A-Za-z\'-]+( et al\.| and [A-Z][A-Za-z\'-]+| & [A-Z][A-Za-z\'-]+)? (19|20)[0-9]{2}[a-z]?\b'
                      r'|§|\bEqs?\.|\bCh\. [0-9]|\|')

C_EXT = {'.c', '.cc', '.cpp', '.cxx', '.h', '.hh', '.hpp', '.hxx', '.inl', '.tpp', '.cu'}
F_EXT = {'.f', '.for', '.f77', '.f90', '.f95', '.f03', '.f08', '.F', '.F90'}
HASH_EXT = {'.cmake', '.py', '.sh', '.bash', '.yml', '.yaml'}


def language(path):
    base = os.path.basename(path)
    ext = os.path.splitext(base)[1]
    if ext in C_EXT:
        return 'c'
    if ext in F_EXT or ext.lower() in F_EXT:
        return 'fortran'
    if base == 'CMakeLists.txt' or ext in HASH_EXT:
        return 'cmake' if (base == 'CMakeLists.txt' or ext == '.cmake') else ('python' if ext == '.py' else 'hash')
    return None


# --------------------------------------------------------------------------- lexers: {line number: comment text}

DOXYGEN_MARK = re.compile(r'^(?:\*+|!<?|/<|/(?=[/!<*\s]|$))+\s*')


def clean(s):
    """comment text without Doxygen markers ( //!, ///<, /** ) and the leading * of a block line"""
    return DOXYGEN_MARK.sub('', s.strip()).strip()


def pp_number_before(text, i):
    """true if text[:i] ends in a C++ pp-number ( 1'000, .5'5, 1e1'0, 0xFF'FF ), so a ' at i is a digit separator"""
    j = i
    while j > 0 and (text[j - 1].isalnum() or text[j - 1] in "_.'"
                     or (text[j - 1] in '+-' and j > 1 and text[j - 2] in 'eEpP')):
        j -= 1
    tok = text[j:i]
    return bool(tok) and (tok[0].isdigit() or (tok[0] == '.' and tok[1:2].isdigit()))


def lex_c(text, code=None):
    """comment text per line; lines that also hold code are added to code; a directive is code"""
    out = {}
    i, n, line = 0, len(text), 1
    code = set() if code is None else code

    def add(ln, s):
        out[ln] = (out.get(ln, '') + ' ' + clean(s)).strip()

    while i < n:
        ch = text[i]
        if ch == '\n':
            line += 1
            i += 1
            continue
        if ch in ' \t\r':
            i += 1
            continue
        if text.startswith('//', i):
            # a line comment; a backslash at its end continues it on the next line
            j = i + 2
            seg_start = j
            while j < n and text[j] != '\n':
                if text[j] == '\\' and j + 1 < n and text[j + 1] == '\n':
                    add(line, text[seg_start:j])
                    line += 1
                    j += 2
                    seg_start = j
                    continue
                j += 1
            add(line, text[seg_start:j])
            i = j
            continue
        if text.startswith('/*', i):
            j = i + 2
            seg_start = j
            while j < n and not text.startswith('*/', j):
                if text[j] == '\n':
                    add(line, text[seg_start:j])
                    line += 1
                    seg_start = j + 1
                j += 1
            add(line, text[seg_start:j])
            i = j + 2
            continue
        code.add(line)
        m = re.match(r'(u8|u|U|L)?R"([^()\\\s]{0,16})\(', text[i:i + 24]) if ch in 'RuUL' else None
        if m and (i == 0 or not (text[i - 1].isalnum() or text[i - 1] == '_')):
            end = text.find(')' + m.group(2) + '"', i + m.end())
            end = n if end < 0 else end + len(m.group(2)) + 2
            line += text.count('\n', i, end)
            i = end
            continue
        if ch == "'" and pp_number_before(text, i):
            i += 1              # digit separator 1'000'000, 0xFF'FF
            continue
        if ch in '"\'':
            j = skip_c_literal(text, i)
            line += text.count('\n', i, j)
            i = j
            continue
        i += 1
    return out


def skip_c_literal(text, i):
    q = text[i]
    j = i + 1
    while j < len(text) and text[j] != q and text[j] != '\n':
        j += 2 if text[j] == '\\' else 1
    return j + 1


def lex_fortran(text, fixed=False):
    out = {}
    in_c = False                # /* */ of the C preprocessor ( -cpp ), as in license headers
    for ln, raw in enumerate(text.split('\n'), 1):
        # strip /* */ first: its text is comment, the rest of the line is Fortran
        rest, k = '', 0
        while k < len(raw):
            if in_c:
                end = raw.find('*/', k)
                out[ln] = (out.get(ln, '') + ' ' + clean(raw[k:end if end >= 0 else len(raw)])).strip()
                if end < 0:
                    k = len(raw)
                    break
                in_c = False
                k = end + 2
                continue
            start = raw.find('/*', k)
            bang = raw.find('!', k)
            if start < 0 or (0 <= bang < start):
                rest += raw[k:]
                break
            rest += raw[k:start]
            in_c = True
            k = start + 2
        raw = rest
        s = raw.strip()
        if fixed and raw[:1] in ('c', 'C', '*'):
            out[ln] = raw[1:].strip()
            continue
        if re.match(r'!\$|!dir\$', s, re.I):
            continue            # !$omp, !$acc, !dir$: directives, not comments
        q = None
        for k, ch in enumerate(raw):
            if q:
                if ch == q:
                    q = None
            elif ch in '"\'':
                q = ch
            elif ch == '!':
                out[ln] = (out.get(ln, '') + ' ' + raw[k + 1:].strip()).strip()
                break
    return out


def lex_hash(text, cmake=False, python=False):
    """# comments for CMake, Python and shell; CMake bracket comments and arguments; Python triple-quoted strings
    are checked like comments"""
    out = {}
    state = None                # (kind, closer): 'comment' / 'argument' bracket, or 'doc'
    carry = None                # a quote still open at the end of the previous line
    for ln, raw in enumerate(text.split('\n'), 1):
        k = 0
        if state:
            kind, closer = state
            end = raw.find(closer)
            if kind in ('comment', 'doc'):
                out[ln] = raw[:end if end >= 0 else len(raw)].strip()
            if end < 0:
                continue
            state = None
            k = end + len(closer)
        if ln == 1 and raw.startswith('#!'):
            continue
        q = carry
        carry = None
        while k < len(raw):
            ch = raw[k]
            if q:
                if ch == '\\' and not cmake:
                    k += 2
                    continue
                if ch == q:
                    q = None
            elif python and raw.startswith(('"""', "'''"), k):
                closer = raw[k:k + 3]
                end = raw.find(closer, k + 3)
                out[ln] = (out.get(ln, '') + ' ' + raw[k + 3:end if end >= 0 else len(raw)]).strip()
                if end < 0:
                    state = ('doc', closer)
                    break
                k = end + 3
                continue
            elif cmake and re.match(r'\[(=*)\[', raw[k:]):
                m = re.match(r'\[(=*)\[', raw[k:])
                closer = ']' + m.group(1) + ']'
                end = raw.find(closer, k + m.end())
                if end < 0:
                    state = ('argument', closer)
                    break
                k = end + len(closer)
                continue
            elif ch in '"\'' and not (cmake and ch == "'"):
                q = ch
            elif ch == '#' and (cmake or python or k == 0 or raw[k - 1] in ' \t;|&('):
                m = re.match(r'#\[(=*)\[', raw[k:]) if cmake else None
                if m:
                    closer = ']' + m.group(1) + ']'
                    rest = raw[k + m.end():]
                    end = rest.find(closer)
                    out[ln] = (out.get(ln, '') + ' ' + rest[:end if end >= 0 else len(rest)]).strip()
                    if end < 0:
                        state = ('comment', closer)
                        break
                    k += m.end() + end + len(closer)
                    continue
                out[ln] = (out.get(ln, '') + ' ' + raw[k + 1:]).strip()
                break
            k += 1
        if q and (not python or raw.endswith('\\')):
            carry = q           # CMake and shell strings span lines; Python only after a backslash
    return out


def code_lines(path, text):
    """line numbers that hold code besides any comment"""
    if language(path) == 'c':
        code = set()
        lex_c(text, code)
        return code
    return {ln for ln, raw in enumerate(text.split('\n'), 1) if not COMMENT_ONLY.match(raw)}


def comments_of(path, text):
    lang = language(path)
    if lang == 'c':
        return lex_c(text)
    if lang == 'fortran':
        return lex_fortran(text, fixed=os.path.splitext(path)[1].lower() in ('.f', '.for', '.f77'))
    if lang in ('cmake', 'python', 'hash'):
        return lex_hash(text, cmake=lang == 'cmake', python=lang == 'python')
    return {}


def license_lines(text, comments):
    """line numbers of the leading license block, exempt from the length rule only"""
    head = text.split('\n')[:20]
    if not any('Copyright' in h for h in head):
        return set()
    skip = set()
    for ln in range(1, len(head) + 1):
        if ln in comments or not head[ln - 1].strip() or head[ln - 1].startswith('#!'):
            skip.add(ln)
        else:
            break
    return skip


COMMENT_ONLY = re.compile(r'^\s*(//|/\*|\*|#|!|$)')


# --------------------------------------------------------------------------- checks

def check_text(path, added, comments, text, skip=()):
    """findings for the added line numbers of one file: (line, level, what, text)"""
    found = []
    tests = path.startswith('tests/') or '/tests/' in path
    code = code_lines(path, text)
    # a TODO( owns a todo/ path in its own comment: consecutive lines that hold nothing but comment
    owner = {}
    first = None
    for ln in sorted(comments):
        alone = ln not in code
        if first is None or ln - 1 not in comments or not alone or ln - 1 not in owner:
            first = ln
        owner[ln] = first
        if not alone:
            first = None
    owned = {owner[ln] for ln in comments if OWNED_TODO.search(comments[ln])}
    for ln in sorted(added):
        if ln not in comments or not comments[ln]:
            continue
        txt = comments[ln]
        for what, rx in BLOCK:
            if rx.search(txt):
                if what == 'todo reference' and owner[ln] in owned:
                    continue
                found.append((ln, 'block', what, txt))
        for what, rx in WARN:
            if rx.search(txt):
                found.append((ln, 'warn', what, txt))
    # length: runs of consecutive added comment lines
    run = []
    for ln in sorted(added) + [None]:
        if ln is not None and ln not in skip and ln in comments and (not run or ln == run[-1] + 1):
            run.append(ln)
            continue
        limit = 1 if tests else 3
        texts = [comments[k] for k in run if comments[k]]
        if len(texts) > limit and not any(CITATION.search(t) for t in texts):
            found.append((run[0], 'warn', f'{len(texts)}-line comment (limit {limit} without citation or table)',
                          texts[0]))
        run = [ln] if (ln is not None and ln not in skip and ln in comments) else []
    return found


# --------------------------------------------------------------------------- git

def git(*args, check=True):
    r = subprocess.run(['git', *args], capture_output=True, text=True)
    if check and r.returncode:
        sys.stderr.write(f"check_comments.py: git {' '.join(args)}: {r.stderr.strip()}\n")
        sys.exit(2)
    return r.stdout


def added_lines(diff_args, paths):
    """{new path: added line numbers}; paths come from -z records, hunks from one diff per file"""
    base = ['-c', 'core.quotePath=false', 'diff', '--no-color', '--no-ext-diff', '-M', '--diff-filter=AMR']
    records = git(*base, '--name-status', '-z', *diff_args, '--', *paths).split('\0')
    files = {}
    k = 0
    while k < len(records) and records[k]:
        status = records[k]
        if status.startswith('R'):
            old, new = records[k + 1], records[k + 2]
            k += 3
        else:
            old = new = records[k + 1]
            k += 2
        lines = set()
        out = git(*base, '-U0', *diff_args, '--', ':(literal)' + old, ':(literal)' + new)
        for l in out.split('\n'):
            if l.startswith('@@ '):
                m = re.match(r'@@ -\S+ \+(\d+)(?:,(\d+))? @@', l)
                start, count = int(m.group(1)), int(m.group(2) if m.group(2) is not None else 1)
                lines.update(range(start, start + count))
        files[new] = lines
    return files


EMPTY_TREE = '4b825dc642cb6eb9a060e54bf8d69288fbee4904'


def content(path, mode, rev):
    if mode == 'staged':
        r = subprocess.run(['git', 'show', ':' + path], capture_output=True)
    elif mode == 'rev':
        r = subprocess.run(['git', 'show', rev[1] + ':' + path], capture_output=True)
    else:
        try:
            with open(path, 'rb') as f:
                return f.read().decode('utf-8', 'replace')
        except OSError:
            return None
    return r.stdout.decode('utf-8', 'replace') if r.returncode == 0 else None


def all_lines(path):
    with open(path, 'rb') as f:
        return set(range(1, f.read().count(b'\n') + 2))


EXCLUSION = re.compile(r':[/]?[!^]|:\([^)]*\bexclude\b')


def unlisted_files(paths, head):
    """named files git does not list, ignored or in a nested repository; exits 2 if a name selects nothing"""
    found = []
    for path in paths:
        if EXCLUSION.match(path):
            continue
        listed = git('ls-files', '-z', '--cached', '--others', '--exclude-standard', '--', path).split('\0')
        # git lists a nested repository as one entry ending in a slash
        if any(f and not f.endswith('/') for f in listed) or git('diff', '--name-only', head, '--', path):
            continue
        if not os.path.isfile(path):
            sys.stderr.write(f'check_comments.py: {path}: no such file, or a directory in which git lists no files; '
                             'name the files directly\n')
            sys.exit(2)
        found.append(path)
    return found


def run(mode, rev, paths, warn_as_error):
    top = git('rev-parse', '--show-toplevel').strip()
    paths = [p if p.startswith(':') else os.path.relpath(os.path.abspath(p), top) for p in paths]
    os.chdir(top)
    head = 'HEAD' if subprocess.run(['git', 'rev-parse', '-q', '--verify', 'HEAD'],
                                    capture_output=True).returncode == 0 else EMPTY_TREE
    if mode == 'rev':
        rev = rev.split('..', 1) if '..' in rev else [rev, 'HEAD']
    diff_args = rev if mode == 'rev' else ['--cached', head] if mode == 'staged' else [head]
    unlisted = unlisted_files(paths, head) if mode == 'tree' else []
    paths = paths or [p for p in DEFAULT_PATHS if os.path.exists(p)]
    paths = [p for p in paths] + [':!*.md']
    files = added_lines(diff_args, paths)
    if mode == 'tree':
        # new files not yet added: every line is new
        for path in git('ls-files', '-z', '--others', '--exclude-standard', '--', *paths).split('\0'):
            if path and language(path):
                files[path] = all_lines(path)
        files.update({path: all_lines(path) for path in unlisted if language(path)})
    blocks = warns = 0
    for path, added in sorted(files.items()):
        if not added or language(path) is None:
            continue
        text = content(path, mode, rev)
        if text is None:
            print(f'{path}: block: cannot read the new version')
            blocks += 1
            continue
        comments = comments_of(path, text)
        for ln, level, what, txt in check_text(path, added, comments, text, license_lines(text, comments)):
            if level == 'warn' and warn_as_error:
                level = 'block'
            blocks += level == 'block'
            warns += level == 'warn'
            print(f'{path}:{ln}: {level}: {what} | {txt[:140]}')
    if blocks or warns:
        print(f'check_comments: {blocks} block(s), {warns} warning(s); rules: doc/commenting_guidelines.md §4, §13')
    return 1 if blocks else 0


# --------------------------------------------------------------------------- hook

HOOK_BODY = f'''#!/usr/bin/env bash
# {HOOK_MARKER}: blocks a commit whose added comments carry history (doc/commenting_guidelines.md §13).
# Bypass once with git commit --no-verify.
TOP="$(git rev-parse --show-toplevel 2>/dev/null)" || exit 0
[ -f "$TOP/scripts/check_comments.py" ] || exit 0
command -v python3 >/dev/null 2>&1 || exit 0
exec python3 -I "$TOP/scripts/check_comments.py" --staged
'''


def hook(install):
    if git('config', '--get', 'core.hooksPath', check=False).strip():
        sys.stderr.write('check_comments.py: core.hooksPath is set; install the hook there by hand\n')
        return 2
    common = os.path.abspath(git('rev-parse', '--git-common-dir').strip())
    path = os.path.join(common, 'hooks', 'pre-commit')
    ours = os.path.exists(path) and HOOK_MARKER in open(path, encoding='utf-8', errors='replace').read()
    if not install:
        if ours:
            os.remove(path)
            print(f'removed {path}')
        else:
            print(f'no {HOOK_MARKER} pre-commit hook installed')
        return 0
    if os.path.islink(path) or (os.path.exists(path) and not ours):
        sys.stderr.write(f'check_comments.py: refusing to overwrite a foreign hook: {path}\n')
        return 2
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w') as f:
        f.write(HOOK_BODY)
    os.chmod(path, 0o755)
    print(f'installed {path} (all worktrees)')
    return 0


# --------------------------------------------------------------------------- self-test

def path_test():
    """run the named-path cases in a scratch repository and return the number of failures"""
    cases = [
        (['kept.sh', ':!*.md'], 0, '', 'sub'),
        (['../ign/bad.sh'], 1, 'ign/bad.sh:2: block', 'sub'),
        (['ign/bad.sh'], 1, 'ign/bad.sh:2: block: register ID'),
        (['ign/good.sh'], 0, ''),
        (['ign/a b.sh'], 1, 'ign/a b.sh:1: block'),
        (['inner/bad.sh'], 1, 'inner/bad.sh:1: block'),
        (['new.sh'], 1, 'new.sh:2: block'),
        (['n*.sh'], 1, 'new.sh:2: block'),
        (['kept.sh', 'ign/bad.sh'], 1, 'ign/bad.sh:2: block'),
        (['ign'], 2, 'ign: no such file'),
        (['inner'], 2, 'inner: no such file'),
        (['missing.sh'], 2, 'missing.sh: no such file'),
        (['kept.sh'], 0, ''),
        (['gone.sh'], 0, ''),
        (['unstaged.sh'], 0, ''),
        (['go*.sh'], 0, ''),
        (['edited.sh'], 1, 'edited.sh:1: block'),
        (['sub'], 0, ''),
        (['sub', ':(glob,exclude)**'], 0, ''),
        (['sub', ':!*'], 0, ''),
        (['.', ':!new.sh', ':!edited.sh'], 0, ''),
        ([], 0, ''),
        (['--staged', 'ign'], 0, ''),
    ]
    files = {'.gitignore': 'ign/\n', 'CMakeLists.txt': '', 'kept.sh': 'x=1 # DR-1\n', 'sub/kept.sh': 'x=1 # DR-1\n',
             'gone.sh': 'x=1\n', 'edited.sh': 'x=1\n', 'unstaged.sh': 'x=1\n',
             'ign/bad.sh': 'x=1\ny=1 # DR-1\n', 'ign/good.sh': 'x=1 # ratio\n',
             'ign/a b.sh': 'x=1 # DR-1\n', 'inner/bad.sh': 'x=1 # DR-1\n'}
    bad = 0
    with tempfile.TemporaryDirectory() as top:
        # isolate from the caller's repository, git configuration and hooks
        env = {k: v for k, v in os.environ.items() if not k.startswith('GIT_')}
        env.update(HOME=top, XDG_CONFIG_HOME=top, GIT_CONFIG_NOSYSTEM='1', GIT_CONFIG_GLOBAL=os.devnull)

        def sh(*args, cwd=''):
            return subprocess.run(args, cwd=os.path.join(top, cwd), env=env, capture_output=True, text=True)

        def write(name, text):
            os.makedirs(os.path.dirname(os.path.join(top, name)), exist_ok=True)
            with open(os.path.join(top, name), 'w') as f:
                f.write(text)

        for name, text in files.items():
            write(name, text)
        for args in (['init', '-q', '--template='], ['init', '-q', '--template=', 'inner'],
                     ['add', '.gitignore', 'CMakeLists.txt', 'sub', 'kept.sh', 'gone.sh', 'edited.sh', 'unstaged.sh'],
                     ['-c', 'user.name=t', '-c', 'user.email=t@t', 'commit', '-q', '-m', 't'],
                     ['rm', '-q', 'gone.sh']):
            r = sh('git', *args)
            if r.returncode:
                print(f'FAIL setting up the scratch repository: {r.stderr.strip()}')
                return 1
        os.remove(os.path.join(top, 'unstaged.sh'))
        write('edited.sh', 'x=1 # DR-1\n')
        write('new.sh', 'x=1\ny=1 # DR-1\n')
        for args, expected, text, *cwd in cases:
            r = sh(sys.executable, '-I', os.path.abspath(__file__), *args, cwd=''.join(cwd))
            if r.returncode != expected or text not in r.stdout + r.stderr:
                bad += 1
                print(f'FAIL paths {args}: expected exit {expected} {text!r}, got {r.returncode} {r.stdout}{r.stderr}')
    return bad


def self_test():
    cases = [
        # (path, source, line, expected level or None, expected 'what' substring)
        ('a.cpp', '// found by Codex\nint x;', 1, 'block', 'AI tool'),
        ('a.cpp', 'int x; // Grok round 2\n', 1, 'block', 'AI tool'),
        ('a.cpp', '/* see\n   DR-155 */\nint x;', 2, 'block', 'register ID'),
        ('a.cpp', '// INC-312: fixed\n', 1, 'block', 'register ID'),
        ('a.cpp', '// the jury asked for this\n', 1, 'block', 'AI tool'),
        ('a.cpp', '// after round 3\n', 1, 'block', 'round label'),
        ('a.cpp', '// probe in tmp/gaseq\n', 1, 'block', 'tmp/ path'),
        ('a.cpp', '// see the devlog\n', 1, 'block', 'devlog'),
        ('a.cpp', '// see todo/plan.md\n', 1, 'block', 'todo reference'),
        ('a.cpp', '// R3: hoist the scratch\n', 1, 'block', 'plan label'),
        ('a.cpp', '// Mutation: drop the guard\n', 1, 'block', 'mutation'),
        ('a.cpp', '// changed 2026-11-30\n', 1, 'block', 'date'),
        ('a.cpp', '// fit of 2026-09\n', 1, 'block', 'date'),
        ('a.cpp', '// previously a copy\n', 1, 'warn', 'history wording'),
        ('a.cpp', '// regression for the bug where\n', 1, 'warn', 'history wording'),
        ('a.f90', 'x = 1 ! Claude fixed this\n', 1, 'block', 'AI tool'),
        ('CMakeLists.txt', 'set(A 1) # DR-12\n', 1, 'block', 'register ID'),
        ('a.cmake', '#[[ reviewed by Grok\n]]\n', 1, 'block', 'AI tool'),
        ('a.py', 'x = 1  # Codex\n', 1, 'block', 'AI tool'),
        ('a.cpp', '// one\n// two\n// three\n// four\n', 1, 'warn', '4-line'),
        ('tests/a.cpp', '// one\n// two\n', 1, 'warn', '2-line'),
        # near misses: must stay quiet
        ('a.cpp', '// a permutation of the nodes\n', 1, None, ''),
        ('a.cpp', '// O3: ozone above 1000 K\n', 1, None, ''),
        ('a.cpp', '// level-2 refinement, refused to converge\n', 1, None, ''),
        ('a.cpp', 'const char * s = "Codex 2026-11-30 DR-1 // tmp/";\n', 1, None, ''),
        ('a.cpp', "char q = '\"'; // a quote\nint y; // ok\n", 2, None, ''),
        ('a.cpp', 'auto s = R"x(// Grok )x";\n', 1, None, ''),
        ('a.cpp', 'int n = 1\'000\'000; // a million\n', 1, None, ''),
        ('a.cpp', '#include "cl_Grok.hpp"\n', 1, None, ''),
        ('a.cpp', '#pragma omp parallel // threads\n', 1, None, ''),
        ('a.cpp', '// Gordon and McBride 1994, Eq. (3.7)\n// two\n// three\n// four\n// five\n', 1, None, ''),
        ('a.cpp', '// TODO(christian): split, see todo/table_split.md\n', 1, None, ''),
        ('a.cpp', '// valid from 2019-2021 data\n', 1, None, ''),
        ('a.f90', '!$omp parallel do\n', 1, None, ''),
        ('a.f90', "print *, 'Grok ! DR-1'\n", 1, None, ''),
        ('a.py', 's = "# Codex"\n', 1, None, ''),
        ('a.py', '"""Codex\nGrok"""\nx = 1\n', 2, 'block', 'AI tool'),
        ('a.sh', '#!/usr/bin/env bash\n', 1, None, ''),
        ('a.cpp', '/* the cut\n   Codex */\n', 2, 'block', 'AI tool'),
        ('a.cpp', '#include <vector> // Codex\n', 1, 'block', 'AI tool'),
        ('a.cpp', 'auto s = u8R"d(x)" // Grok )d"; // ok\n', 1, None, ''),
        ('a.cpp', 'char c = \'\\\'\'; // DR-4\n', 1, 'block', 'register ID'),
        ('a.cpp', '// first \\\n   Codex\n', 2, 'block', 'AI tool'),
        ('a.cpp', '// CODEX said so\n', 1, 'block', 'AI tool'),
        ('a.cpp', '// before the fix this was copied\n', 1, 'block', 'fix history'),
        ('a.cpp', '// on 2026/08/21\n', 1, 'block', 'date'),
        ('a.cpp', '// we used to copy here\n', 1, 'warn', 'history wording'),
        ('a.cpp', '// both reviewers asked\n', 1, 'warn', 'reviewer'),
        ('a.cpp', '// Created by claude on 1/11/25\n', 1, 'warn', 'short date'),
        ('a.cpp', '/*\n * Copyright (c) 2026, X\n * See todo/falsification.md ( D1 )\n */\n', 3, 'block', 'todo reference'),
        ('a.cpp', '// TODO(christian): split this table;\n// plan in todo/table_split.md\n', 2, None, ''),
        ('a.cpp', '// cost around 1 KiB\n', 1, None, ''),
        ('a.cpp', '// §1.4  Mutation  [semantic]\n', 1, None, ''),
        ('a.cpp', '// written to /tmp/out.vtk\n', 1, None, ''),
        ('a.cpp', '// it is used to compute the flux\n', 1, None, ''),
        ('a.cpp', '// span 2020-21\n', 1, None, ''),
        ('a.cpp', '// years 2019-2021\n', 1, None, ''),
        ('a.cpp', '// HL-2 mode\n', 1, None, ''),
        ('a.f', 'C     Grok wrote this\n      X = 1\n', 1, 'block', 'AI tool'),
        ('a.f90', '!$omp parallel do ! DR-9\n', 1, None, ''),
        ('a.cmake', 'set(A "#[[ Codex ]]")\n', 1, None, ''),
        ('a.cpp', "auto c = L'/'; // Codex\n", 1, 'block', 'AI tool'),
        ('a.cpp', "auto k = u8'\"'; // Codex\n", 1, 'block', 'AI tool'),
        ('a.cpp', "auto h = 0xFF'FF; // Codex\n", 1, 'block', 'AI tool'),
        ('a.hpp', '#define S "ab\\\nc"\n// DR-1\n', 3, 'block', 'register ID'),
        ('a.f90', '/*\n * changed 2026-11-30\n */\n      x = 1\n', 2, 'block', 'date'),
        ('a.py', '"""note\nend""" # DR-1\n', 2, 'block', 'register ID'),
        ('a.cmake', '#[[\nok\n]] # DR-1\n', 3, 'block', 'register ID'),
        ('a.cmake', '#[[\nCodex\n]]\n', 2, 'block', 'AI tool'),
        ('a.cmake', 'set(A [[ Codex ]])\n', 1, None, ''),
        ('a.cmake', 'set(X [[\n# Codex\n]])\n', 2, None, ''),
        ('a.cpp', '// /tmp/out.vtk\n', 1, None, ''),
        ('a.cpp', '// TODO(cm): later\nint x; // todo/not_the_task.md\n', 2, 'block', 'todo reference'),
        ('a.sh', 'n=${#codex}\n', 1, None, ''),
        ('a.sh', 'n=1 # Codex\n', 1, 'block', 'AI tool'),
        ('a.cpp', '// Before the fix it copied\n', 1, 'block', 'fix history'),
        ('a.cpp', '/*\n * R3: hoist\n */\n', 2, 'block', 'plan label'),
        ('a.cpp', "double x = 1.5'5; // DR-1\n", 1, 'block', 'register ID'),
        ('a.cpp', "double y = 1e1'0; // DR-1\n", 1, 'block', 'register ID'),
        ('a.cpp', "auto z = 0x1.a'bcp+2; // Codex\n", 1, 'block', 'AI tool'),
        ('a.hpp', "#define N 1'000 // DR-1\n", 1, 'block', 'register ID'),
        ('a.hpp', "#define N 1'000\n// DR-1\n", 2, 'block', 'register ID'),
        ('a.hpp', '#define S R"x(a " // Codex )x"\n', 1, None, ''),
        ('a.hpp', '#define S R"x(a " )x" // DR-1\n', 1, 'block', 'register ID'),
        ('a.cpp', '// TODO(cm): later\n#include "a.h" // todo/not_the_task.md\n', 2, 'block', 'todo reference'),
        ('a.cpp', '// TODO(cm): later\n*ptr = 1; // todo/not_the_task.md\n', 2, 'block', 'todo reference'),
        ('a.cpp', '/* TODO(cm): drop the fallback\n   see todo/table_split.md */\n', 2, None, ''),
        ('a.py', 'x = "ab\\\nc"  # DR-1\n', 2, 'block', 'register ID'),
        ('a.py', 'x = "ab\\\n# DR-1"\n', 2, None, ''),
        ('a.f90', '      x = 1 /* DR-1 */\n', 1, 'block', 'register ID'),
        ('a.f90', '/* ratio */ ! DR-1\n', 1, 'block', 'register ID'),
        ('a.cpp', '// see ../tmp/ai_exchange/x.md\n', 1, 'block', 'tmp/ path'),
    ]
    def failing(verbose):
        bad = 0
        for path, src, ln, level, what in cases:
            comments = comments_of(path, src)
            lines = set(range(1, src.count('\n') + 2))
            hits = [f for f in check_text(path, lines, comments, src) if f[0] == ln]
            ok = (not hits) if level is None else any(h[1] == level and what in h[2] for h in hits)
            if not ok:
                bad += 1
                if verbose:
                    print(f'FAIL {path} {src!r} line {ln}: expected {level} {what!r}, got {hits}')
        return bad

    failures = failing(True) + path_test()
    if failures:
        print(f'self-test FAILED: {failures} case(s)')
        return 1

    # a pattern whose deletion no case notices is untested
    never = re.compile(r'(?!)')
    for table in (BLOCK, WARN):
        for k, (what, rx) in enumerate(table):
            table[k] = (what, never)
            caught = failing(False)
            table[k] = (what, rx)
            if not caught:
                print(f'self-test FAILED: deleting the pattern {what!r} goes unnoticed')
                return 1
    print(f'self-test passed ({len(cases)} cases; every pattern is needed by one; named paths checked)')
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    g = ap.add_mutually_exclusive_group()
    g.add_argument('--staged', action='store_true', help='index against HEAD')
    g.add_argument('--rev', metavar='A[..B]', help='A..B, B defaults to HEAD')
    g.add_argument('--self-test', action='store_true')
    g.add_argument('--install-hook', action='store_true')
    g.add_argument('--uninstall-hook', action='store_true')
    ap.add_argument('--warn-as-error', action='store_true')
    ap.add_argument('paths', nargs='*')
    a = ap.parse_args()
    if a.self_test:
        return self_test()
    if a.install_hook or a.uninstall_hook:
        return hook(a.install_hook)
    mode = 'staged' if a.staged else 'rev' if a.rev else 'tree'
    return run(mode, a.rev, a.paths, a.warn_as_error)


if __name__ == '__main__':
    sys.exit(main())
