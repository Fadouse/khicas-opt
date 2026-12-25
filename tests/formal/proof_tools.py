"""Shared ILP32 loop instrumentation and Lean dependency checks."""
import re
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def instrument(source, function, folder):
    """Build the 32-bit big-endian GOTO program and check its target ABI."""
    original, inst = folder / 'input.gb', folder / 'checked.gb'
    sdk = []
    if sys.platform == 'darwin':
        root = subprocess.check_output(['xcrun', '--show-sdk-path'], text=True).strip()
        sdk = ['-isystem', root + '/usr/include']
    commands = [
        ['goto-cc', '-m32', '-mbig-endian', '--function', function, *sdk,
         str(source), '-o', str(original)],
        ['goto-instrument', '--apply-loop-contracts', str(original), str(inst)],
        ['goto-instrument', '--show-symbol-table', str(inst)],
    ]
    for cmd in commands:
        result = subprocess.run(cmd, cwd=ROOT, timeout=90, text=True, capture_output=True)
        if result.returncode:
            raise RuntimeError((cmd, result.stdout[-500:], result.stderr[-1000:]))
    for key, expected in [('pointer_width', 32), ('int_width', 32), ('long_int_width', 32),
                          ('endianness', 2)]:
        field = re.search(r'Symbol[.]+: __CPROVER_architecture_' + key +
                          r'\n(?:[^\n]+\n)*?Value[.]+: \(.*?\)(\d+)\n', result.stdout)
        if not field or int(field[1]) != expected:
            raise AssertionError(('wrong GOTO target', key, expected))
    return inst


def require_induction(function, properties, loops):
    if function not in loops:
        return
    for expected in ('loop invariant before entry', 'loop invariant is preserved',
                     'decreases clause', 'instrumentation was not truncated'):
        found = {p['sourceLocation']['line'] for p in properties
                 if expected in p.get('description', '')}
        if len(found) < loops[function]:
            raise AssertionError((function, 'missing loop checks', expected, found))


def lean_proofs(executable, module, required):
    """Check every theorem and inspect its transitive axiom dependencies."""
    source = module.read_text()
    root = module.stem
    names, namespace = [], []
    for kind, name in re.findall(r'^(namespace|end|theorem) (\w+)', source, re.M):
        if kind == 'namespace':
            namespace.append(name)
        elif kind == 'end':
            if namespace.pop() != name:
                raise AssertionError(('unbalanced namespace', name))
        else:
            names.append('.'.join([*namespace[1:], name]))
    if namespace or len(names) != len(set(names)):
        raise AssertionError(('unbalanced namespaces or duplicate theorems', module))
    if not required <= set(names):
        raise AssertionError(('missing contracts in ' + root, required - set(names)))
    audit = ''.join(f'#print axioms {root}.{name}\n' for name in names)
    with tempfile.TemporaryDirectory(prefix='khicas-lean-') as tmp:
        path = Path(tmp) / module.name
        path.write_text(source + '\n' + audit)
        run = subprocess.run([executable, '-DwarningAsError=true', str(path)],
                             capture_output=True, text=True, cwd=ROOT, timeout=120)
    if run.returncode or run.stderr:
        raise AssertionError((run.stdout, run.stderr))
    deps = {}
    for name, axioms in re.findall(
            rf"'{root}\.([\w.]+)' (?:does not depend on any axioms|depends on axioms:\s*\[([^]]*)\])",
            run.stdout):
        used = set(axioms.replace(',', ' ').split())
        if not used <= {'propext', 'Classical.choice', 'Quot.sound'}:
            raise AssertionError((name, 'unexpected Lean axiom', used))
        deps[name] = sorted(used)
    if set(deps) != set(names):
        raise AssertionError(('incomplete axiom audit', run.stdout))
    print(f'Lean checked {len(deps)} {root} theorems and their axiom dependencies', flush=True)
    return deps
