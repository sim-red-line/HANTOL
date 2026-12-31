"""Draw the two panels from graphics.py as a standalone SVG, using only Python."""
import argparse
import csv
from pathlib import Path
from xml.etree import ElementTree as ET

ROOT = Path(__file__).resolve().parent
INK, TEAL, RUST, GRAY = '#162c41', '#00756a', '#a64419', '#536576'


def data(folder, filename, fields):
    with (folder / filename).open(encoding='ascii', newline='') as f:
        rows = csv.reader(f, delimiter='\t')
        if next(rows) != fields.split():
            raise ValueError(filename + ' has unexpected columns')
        return [tuple(map(float, row)) for row in rows]


def draw(folder):
    left = data(folder, 'left.tsv', 'a limit_nat')
    right = data(folder, 'right.tsv', 'log10_inv_rejection construction limit')
    if len(left) != 203 or len(right) != 11:
        raise ValueError('Expected the complete pair of figure tables')
    svg = ET.Element('svg', xmlns='http://www.w3.org/2000/svg', width='1220',
                     height='520', viewBox='0 0 1220 520', role='img',
                     **{'font-family': 'DejaVu Sans, Arial, sans-serif'})
    ET.SubElement(svg, 'title').text = 'Information gain and the cost of acceptance'
    ET.SubElement(svg, 'desc').text = (
        'Left: the exact gain through 0.157 and a limiting lower bound thereafter. '
        'Right: normalized gains at matched acceptance rates near one.')
    ET.SubElement(svg, 'rect', width='1220', height='520', fill='white')

    def text(x, y, message, anchor='middle', size=15, color=INK, weight='normal', rotate=False):
        attrs = {'text-anchor': anchor, 'font-size': str(size), 'font-weight': weight}
        if rotate:
            attrs['transform'] = f'rotate(-90 {x} {y})'
        ET.SubElement(svg, 'text', x=str(x), y=str(y), fill=color, **attrs).text = message

    def path(points, color=INK, width=1.5, dash='none'):
        coords = ' '.join(f'{x:.3f},{y:.3f}' for x, y in points)
        ET.SubElement(svg, 'polyline', points=coords, fill='none', stroke=color,
                      **{'stroke-width': str(width), 'stroke-dasharray': dash})

    def dot(x, y, color, hollow=False):
        ET.SubElement(svg, 'circle', cx=f'{x:.3f}', cy=f'{y:.3f}', r='4.6',
                      stroke=color, fill='white' if hollow else color, **{'stroke-width': '2'})

    def axes(x0, title, xlabel, ylabel, xmax, ymax, xticks, yticks):
        def X(x):
            return x0 + 482 * x / xmax

        def Y(y):
            return 351 - 281 * y / ymax

        text(x0, 41, title, 'start', 21, weight='bold')
        for y in yticks:
            path([(x0, Y(y)), (X(xmax), Y(y))], '#dae2e9', 1)
            text(x0 - 12, Y(y) + 5, f'{y:g}', 'end', 14, GRAY)
        for x in xticks:
            path([(X(x), 351), (X(x), 357)])
            text(X(x), 376, f'{x:g}', size=14, color=GRAY)
        path([(x0, 70), (x0, 351), (X(xmax), 351)])
        text(x0 + 241, 408, xlabel, size=17)
        text(x0 - 62, 211, ylabel, size=16, rotate=True)
        return X, Y

    X, Y = axes(89, '(a) Gain at a required acceptance rate', 'Acceptance floor a',
                'Gain (nats)', 1, .412, [i / 5 for i in range(6)], [i / 10 for i in range(5)])
    boundary = .157
    value = dict(left)[boundary]
    switch, height = min(left, key=lambda pair: abs(pair[0] - .480683628322))
    path([(X(boundary), Y(value)), (X(1), Y(value))], GRAY, 2, '2 5')
    path([(X(x), Y(y)) for x, y in left if x <= boundary], TEAL, 3.6)
    path([(X(x), Y(y)) for x, y in left if x >= boundary], INK, 2.3, '8 5')
    dot(X(boundary), Y(value), TEAL)
    dot(X(switch), Y(height), INK, True)
    text(X(.98), Y(value) - 10, 'Monotonicity bound', 'end', 14, GRAY)
    text(X(.57), Y(height) - 5, 'Switch at 0.481', 'start', 14)
    path([(89, 449), (121, 449)], TEAL, 3.6)
    text(133, 454, 'Exact optimum through a = 0.157', 'start')
    path([(89, 480), (121, 480)], INK, 2.3, '8 5')
    text(133, 485, 'Large-D limit, a lower bound beyond 0.157', 'start')

    X, Y = axes(698, '(b) Rare rejection', 'log₁₀(1/e)   with e = 1 − a',
                'Gain / [e ln(1/e)]', 48, .281, range(0, 49, 10), [i / 20 for i in range(6)])
    path([(X(0), Y(.25)), (X(48), Y(.25))], GRAY, 2, '8 5')
    text(X(47), Y(.25) - 10, 'Asymptotic optimum 1/4', 'end', 14, GRAY)
    for x, y, limit in right:
        dot(X(x), Y(y), RUST)
        dot(X(x), Y(limit), INK, True)
    dot(712, 449, RUST)
    text(732, 454, 'One rare input, finite D', 'start')
    dot(712, 480, INK, True)
    text(732, 485, 'Large-D limit at the same acceptance floor', 'start')
    return ET.ElementTree(svg)


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('output', type=Path, help='new .svg outside the verification directory')
    cli.add_argument('--tables', type=Path, default=ROOT / 'reference')
    args = cli.parse_args()
    if args.output.suffix.lower() != '.svg' or args.output.resolve().is_relative_to(ROOT):
        cli.error('Choose a .svg path outside the verification directory')
    figure = draw(args.tables)
    ET.indent(figure)
    with args.output.open('xb') as stream:
        figure.write(stream, encoding='utf-8', xml_declaration=True)
    print('Wrote', args.output)
