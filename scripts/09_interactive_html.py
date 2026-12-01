"""Interactive full-year control charts (self-contained HTML).

Builds Supplementary_interactive_chart_<analyte>.html from interactive/template.html,
interactive/study_<analyte>.json (daily aggregates, start-up limits, bias-detection
results, comparison settings) and a bundled copy of plotly.js (interactive/plotly.min.js).

Usage: python scripts/09_interactive_html.py <output directory>
"""
import json
import os
import sys

here = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'interactive')
out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(here, 'out')
os.makedirs(out, exist_ok=True)

template = open(os.path.join(here, 'template.html'), encoding='utf-8').read()
plotly = open(os.path.join(here, 'plotly.min.js'), encoding='utf-8').read()

for k in ('creatinine', 'sodium'):
    data = open(os.path.join(here, f'study_{k}.json'), encoding='utf-8').read()
    html = (template.replace('/*TITLE*/', f'{k.capitalize()} interactive PBRTQC chart')
            .replace('/*DATA*/', data.replace('</', r'<\/'))
            .replace('/*PLOTLY*/', plotly.replace('</script', r'<\/script')))
    with open(os.path.join(out, f'Supplementary_interactive_chart_{k}.html'), 'w', encoding='utf-8') as f:
        f.write(html)
    print('written', k, len(html))
