#!/usr/bin/env python3
# BELFEM -- The Berkeley Lab Finite Element Framework
# Copyright (c) 2026, The Regents of the University of California,
# through Lawrence Berkeley National Laboratory (subject to receipt of any required
# approvals from the U.S. Dept. of Energy).  All rights reserved.
#
# Developers: Christian Messe, Gregory Giard
#
# See the top-level LICENSE file for the complete license and disclaimer.

"""The pyramid functions of cl_IF_PYRA5.hpp, cl_IF_PYRA13.hpp and cl_IF_PYRA14.hpp.

  pyramid.py check   read param_coords and every entry of N, dNdXi and d2NdXi2 from
                     the three headers and let conditions.mac test them (exit 0 = all hold)
  pyramid.py selftest  show that the reader of check ignores entries that are commented out
  pyramid.py emit    derive the functions for the nodes param_coords states (derive.mac)
                     and write N, dNdXi and d2NdXi2 into the three headers

Both read the node coordinates from the C++, so the node numbering has one source.
Needs Maxima: on the PATH, or named by the environment variable MAXIMA.
"""
import ast, os, re, subprocess, sys, tempfile
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
LAGRANGE = HERE.parents[2] / 'lagrange'
MAXIMA = os.environ.get('MAXIMA', 'maxima')
NODES = (5, 13, 14)
# function, output argument, Maxima tag, number of rows
TABLES = (('N', 'aN', 'N', 1), ('dNdXi', 'adNdXi', 'dN', 3), ('d2NdXi2', 'ad2NdXi2', 'd2N', 6))
RULE = '//' + 78 * '-'
APEX = 'the second derivatives of the pyramid functions are unbounded at the apex'
CONDITIONS = 10  # lines conditions.mac prints per element
INCLUDE = '#include "cl_IF_InterpolationFunctionTemplate.hpp"\n'
COLLAPSE = '#include "fn_IF_pyramid_collapse.hpp"\n'
SPACE = {5: 'Gillette 2016, eq. (3.1), r = 1: P1 + { xi * eta / t }; TRI3 on the triangular faces, QUAD4 on the base',
         13: 'Gillette 2016, eq. (3.6), r = 2: P2 + xi * eta / t * { 1, xi, eta }; TRI6 and QUAD8 on the faces',
         14: 'Gillette 2016, eq. (3.1), r = 2: the space of PYRA13 and ( xi * eta / t )^2; QUAD9 on the base'}


def header(n):
    return LAGRANGE / f'cl_IF_PYRA{n}.hpp'


def code(text):
    """the text the compiler sees: comments blanked, so that a commented-out entry does not count"""
    text = re.sub(r'/\*.*?\*/', lambda m: re.sub(r'[^\n]', ' ', m.group()), text, flags=re.S)
    return re.sub(r'//(?!-{20}).*', '', text)


def body(text, function):
    """the definition of one member function, up to the rule that closes it"""
    text = code(text)
    start = re.search(r'::\s*' + function + r'\s*\(', text)
    if not start:
        sys.exit(f'{function} not found')
    return text[start.start():text.index(RULE, start.start())]


def rational(literal):
    return str(Fraction(literal))


def node_table(n):
    entries = re.findall(r'aXiHat\(\s*(\d+)\s*,\s*(\d+)\s*\)\s*=\s*([-+0-9.]+)\s*;', body(header(n).read_text(), 'param_coords'))
    x = [[None] * 3 for _ in range(n)]
    for d, k, value in entries:
        x[int(k)][int(d)] = rational(value)
    if len(entries) != 3 * n or any(c is None for p in x for c in p):
        sys.exit(f'PYRA{n}: param_coords does not state 3 x {n} coordinates')
    return f'X{n}:[' + ','.join('[' + ','.join(p) + ']' for p in x) + ']$'


def maxima(script, extra):
    """run a script of this directory in a scratch directory that also holds the files of extra"""
    with tempfile.TemporaryDirectory() as scratch:
        for name, content in extra.items():
            Path(scratch, name).write_text(content)
        Path(scratch, script).write_text((HERE / script).read_text())
        run = subprocess.run([MAXIMA, '--very-quiet', '-b', script], cwd=scratch, capture_output=True, text=True)
    if run.returncode != 0 or 'error' in run.stdout.lower():
        sys.exit(f'{script} failed:\n{run.stdout}\n{run.stderr}')
    return [line.strip() for line in run.stdout.splitlines() if line.startswith('PYRA')]


def nodes_mac():
    return '\n'.join(node_table(n) for n in NODES) + '\n'


# ---------------------------------------------------------------- check


def table_mac():
    lines = []
    for n in NODES:
        text = header(n).read_text()
        for function, argument, tag, rows in TABLES:
            entries = re.findall(argument + r'\(\s*(\d+)\s*,\s*(\d+)\s*\)\s*=\s*([^;]+);', body(text, function))
            if sorted((int(i), int(k)) for i, k, _ in entries) != [(i, k) for i in range(rows) for k in range(n)]:
                sys.exit(f'PYRA{n}::{function} does not state each of its {rows} x {n} entries once')
            for i, k, expression in entries:
                expression = re.sub(r'\d+\.\d*', lambda m: '(' + rational(m.group()) + ')', ''.join(expression.split()))
                if set(re.findall(r'[A-Za-z_]\w*', expression)) - {'a', 'b', 't'}:
                    sys.exit(f'PYRA{n}::{function}( {i}, {k} ) uses a name other than a, b, t: {expression}')
                lines.append(f'PYRA{n}_{tag}[{i},{k}]:{expression}$')
    return '\n'.join(lines) + '\n'


def check():
    lines = maxima('conditions.mac', {'nodes.mac': nodes_mac(), 'table.mac': table_mac()})
    print('\n'.join(lines))
    failed = [line for line in lines if not line.endswith('true')]
    if len(lines) != CONDITIONS * len(NODES) or failed:
        sys.exit(f'{len(failed)} of {len(lines)} conditions fail ( {CONDITIONS * len(NODES)} expected )')
    print(f'all {len(lines)} conditions hold')


# ---------------------------------------------------------------- emit


def product(node):
    """coefficient, numerator factors and denominator factors of a product"""
    if isinstance(node, ast.Constant):
        return Fraction(node.value), [], []
    if isinstance(node, ast.UnaryOp):
        c, up, down = product(node.operand)
        return -c, up, down
    if isinstance(node, ast.BinOp) and isinstance(node.op, (ast.Mult, ast.Div)):
        c0, up0, down0 = product(node.left)
        c1, up1, down1 = product(node.right)
        if isinstance(node.op, ast.Mult):
            return c0 * c1, up0 + up1, down0 + down1
        return c0 / c1, up0 + down1, down0 + up1
    if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Pow):
        c, up, down = product(node.left)
        power = node.right.value
        return c ** power, up * power, down * power
    return Fraction(1), [node], []


def terms(node, sign=1):
    if isinstance(node, ast.BinOp) and isinstance(node.op, (ast.Add, ast.Sub)):
        return terms(node.left, sign) + terms(node.right, sign if isinstance(node.op, ast.Add) else -sign)
    c, up, down = product(node)
    if len(up) == 1 and not down and isinstance(up[0], ast.BinOp) and isinstance(up[0].op, (ast.Add, ast.Sub)):
        # c * ( sum ) standing as a term: keep the sum together unless the coefficient is +-1
        if abs(c) == 1:
            return terms(up[0], sign * int(c))
    return [(sign * c, up, down)]


def factor(node):
    return node.id if isinstance(node, ast.Name) else '( ' + cpp(node) + ' )'


def cpp(node):
    """a Maxima expression tree as C++ in the house spacing, every number a real literal"""
    out = ''
    # a positive term leads, so that 1 - t does not read -t + 1
    for c, up, down in sorted(terms(node), key=lambda term: term[0] < 0):
        parts = [factor(f) for f in up]
        if abs(c) != 1 or not parts:
            if abs(c).denominator & (abs(c).denominator - 1):
                sys.exit(f'coefficient {c} has no finite binary literal')
            parts.insert(0, repr(float(abs(c))))
        term = ' * '.join(parts) + ''.join(' / ' + factor(f) for f in down)
        out += (('-' if c < 0 else '') + term) if not out else ((' - ' if c < 0 else ' + ') + term)
    return out


def function_text(n, function, argument, rows, expressions):
    lines = ['        template<>', '        void', '        InterpolationFunctionTemplate<',
             f'                GeometryType::PYRA, InterpolationType::LAGRANGE, 3, {n} >',
             f'        ::{function}(', '                const Vector< real > & aXi,',
             f'                Matrix< real > & {argument} ) const', '        {']
    if function == 'N':
        lines += [f'            // {SPACE[n]}']
    lines += ['            real a, b, t ;', '            pyramid_collapse( aXi, a, b, t );', '']
    if function == 'd2NdXi2':
        lines += [f'            BELFEM_ERROR( t != 0.0, "{APEX}" );', '']
    lines += [f'            {argument}.set_size( {rows}, {n} );']
    for k in range(n):
        if rows > 1 or k == 0:
            lines.append('')
        for i in range(rows):
            lines.append(f'            {argument}( {i}, {k:{len(str(n - 1))}d} ) = {expressions[i, k]} ;')
    return '\n'.join(lines + ['        }', '', ''])


def emit():
    derived = {}
    for line in maxima('derive.mac', {'nodes.mac': nodes_mac()}):
        tag, expression = line.split('|')
        element, table, i, k = tag.split()
        derived[element, table, int(i), int(k)] = cpp(ast.parse(expression.strip().replace('^', '**'), mode='eval').body)
    for n in NODES:
        text = header(n).read_text()
        first = text.rindex(RULE, 0, text.index('::N(') if '::N(' in text else re.search(r'::\s*N\s*\(', text).start())
        last = text.rindex(RULE)
        blocks = []
        for function, argument, tag, rows in TABLES:
            expressions = {(i, k): derived[f'PYRA{n}', tag, i, k] for i in range(rows) for k in range(n)}
            blocks.append(function_text(n, function, argument, rows, expressions))
        if COLLAPSE not in text:
            text = text.replace(INCLUDE, INCLUDE + COLLAPSE)
            first += len(COLLAPSE)
            last += len(COLLAPSE)
        header(n).write_text(text[:first] + RULE + '\n\n' + (RULE + '\n\n').join(blocks) + text[last:])
        print(f'wrote {header(n).name}')


def selftest():
    """the reader must not count an entry that is commented out"""
    text = header(5).read_text()
    entry = re.search(r'\n( *)(aN\( 0, 0 \) = [^;]+;)', text)
    for commented in (f'\n{entry.group(1)}// {entry.group(2)}', f'\n{entry.group(1)}/* {entry.group(2)} */'):
        if 'aN( 0, 0 )' in body(text.replace(entry.group(0), commented), 'N'):
            sys.exit('selftest: a commented-out entry is still read')
    if 'aN( 0, 0 )' not in body(text, 'N'):
        sys.exit('selftest: the entry itself is not read')
    print('selftest: commented-out entries are not read')


if __name__ == '__main__':
    if len(sys.argv) != 2 or sys.argv[1] not in ('check', 'emit', 'selftest'):
        sys.exit(__doc__)
    {'check': check, 'emit': emit, 'selftest': selftest}[sys.argv[1]]()
