"""Writes every numerical table body (tab_*.tex) and every number quoted in the text (numbers.tex) from the result files.
Nothing is typed by hand: the manuscript \\input's these files."""
import csv, json
R = '../results/'
def rd(f, skip_comments=True):
    return [r for r in csv.reader(open(R + f)) if r and not (skip_comments and r[0].startswith('#'))]
def fl(r): return [float(x) for x in r]
def w(name, lines): open(R + name, 'w').write('\n'.join(lines) + '\n')
mac = []; devs = []
def M(name, val, fmt): mac.append('\\newcommand{\\%s}{%s}' % (name, fmt.format(val)))

# Table: polynomial model
sc = rd('modelM_scaling.csv')[1:]
w('tab_M.tex', [f"{float(r[0]):.4f} & {float(r[1]):.5f} & {float(r[2]):.5f} & {float(r[3]):.4f} & {float(r[4]):.4f}\\\\" for r in sc])
# Generator
sm = rd('smib_curves.csv')[1:]
w('tab_S.tex', [f"{float(r[0]):.4f} & {float(r[1])*1e3:.5f} & {float(r[2])*1e3:.5f} & {float(r[3]):.5f}\\\\" for r in sm])
co = rd('smib_coefficients.csv')
w('tab_S2.tex', [f"{float(r[0]):.5f} & {float(r[1])*1e4:.4f} & {float(r[2])*1e3:.4f} & {float(r[3]):.5f} & {float(r[4]):.5f}\\\\" for r in co[4:]])
cd = dict(zip(co[0], fl(co[1])))
M('SA', cd['A'], '{:.4g}'); M('SB', cd['B'], '{:.4g}'); M('SNU', cd['nu_k'], '{:.4g}')
last = fl(co[-1]); M('SslopeDev', abs(last[3] / last[4] - 1) * 100, '{:.2f}'); first = fl(co[4]); M('SslopeDevFirst', abs(first[3] / first[4] - 1) * 100, '{:.2f}')
M('SratioLast', fl(sm[-1])[3], '{:.5f}')
# Curves: Mishra, network-calibrated, circuit.  columns: dP,delta_tz,delta_hom,kappa_tz,kappa_hom,ratio,slope,trJ_hom,trJ_hom_over_delta_hom
pb = {r[0].strip("'"): dict(zip(rd('pullback.csv', False)[0], r)) for r in rd('pullback.csv', False)[1:]}
for nm, fn, key, tag in (('Mi', 'mishra_curves.csv', 'mishra', 'Mi'), ('Ie', 'mishra_curves_ieee14.csv', 'ieee14', 'Ie'), ('Ci', 'circuit_curves.csv', 'circuit', 'Ci')):
    rows = [fl(r) for r in rd(fn)[1:]]
    lines = []
    for v in rows:
        if nm == 'Ci':
            lines.append(f"{v[0]:.4f} & {v[1]*1e4:.3f} & {v[2]*1e4:.3f} & {v[3]:.5f} & {v[4]:.5f} & {v[5]:.5f} & {v[6]:.3f} & {v[8]:.4f}\\\\")
        else:
            lines.append(f"{v[0]:.4f} & {v[1]*1e4:.3f} & {v[2]*1e4:.3f} & {v[3]:.5f} & {v[4]:.5f} & {v[5]:.5f} & {v[6]:.3f} & {v[8]:.4f}\\\\")
    w(f'tab_{nm}.tex', lines)
    B = float(pb[key]['B']); nu = float(pb[key]['nu']); A = float(pb[key]['A']); v = rows[-1]
    M(nm + 'A', A, '{:.5g}'); M(nm + 'B', B, '{:.5g}'); M(nm + 'NU', nu, '{:.5g}')
    dv = [abs(v[8] / (-2 * B / 7) - 1) * 100, abs(v[5] / (6 / 7) - 1) * 100, abs(v[6] / (2 * B / nu) - 1) * 100]; devs += dv
    M(nm + 'DevTr', dv[0], '{:.3f}'); M(nm + 'DevRatio', dv[1], '{:.3f}'); M(nm + 'DevSlope', dv[2], '{:.3f}')
    M(nm + 'TrPred', -2 * B / 7, '{:.4f}'); M(nm + 'SlopePred', 2 * B / nu, '{:.3f}'); M(nm + 'dPlast', v[0], '{:.4f}')
    M(nm + 'DeltaLast', v[1] * 1e4, '{:.3f}')
# pullback table
pr = rd('pullback.csv', False)[1:]
nice = {"'generator'": 'Generator', "'mishra'": 'Mishra, $k_0=-4$', "'ieee14'": 'Network-calibrated', "'circuit'": 'Circuit'}
w('tab_PB.tex', [f"{nice[r[0]]} & {float(r[2]):.4g} & {float(r[3]):.4g} & {float(r[5]):.1e} & {float(r[4]):.4g} & {float(r[6]):.4g} & {float(r[7]):.4g} & {float(r[13])/float(r[14]):.4f}\\\\" for r in pr])
# robustness
rb = rd('robustness.csv')[1:]
lab = {'base': 'base circuit', 'series resistance R=2': '$R=2$', 'capacitance c2=0.7': '$g=-x(1+0.7x)$', 'quartic q4=1': '$+x^4$ in $I_D$', 'coupling s=0.5': '$f_1=y(1+0.5x)-I_D$', 'inductor ell=0.8': '$L(1+0.8(i-i_0))$', 'all four': 'all four'}
cases = {}
for r in rb: cases.setdefault(r[0], []).append(r)
lines = []; omin = 9; omax = -9; dmax = 0
for k, rr in cases.items():
    f = rr[-1]; v = [float(x) for x in f[1:]]
    lines.append(f"{lab.get(k, k)} & {v[1]:.0f} & {v[4]*1e3:.2f} & {v[6]*100:.3f} & {v[7]*100:.3f} & {v[8]*100:.3f} & {v[9]:.2f} & {v[10]:.2f} & {v[11]:.2f}\\\\")
    for o in v[9:12]: omin = min(omin, o); omax = max(omax, o)
    dmax = max(dmax, v[6], v[7], v[8])
w('tab_R.tex', lines); M('RobDevMax', dmax * 100, '{:.2f}'); M('RobOrdMin', omin, '{:.2f}'); M('RobOrdMax', omax, '{:.2f}'); M('RobDeltaFinest', float(cases['base'][-1][5]) * 1e3, '{:.2f}')
# worked example
o = json.load(open(R + 'worked_example.json'))
names = {'X': 'WX', 'Ql': 'WQl', 'y_star': 'Wystar', 'P_nose': 'WPnose', 'k0': 'Wkzero', 'A': 'WA', 'B': 'WB', 'nu': 'Wnu', 'g_x': 'Wgx', 'g_y': 'Wgy', 'f1y': 'Wfly', 'f2x': 'Wftx', 'f2y': 'Wfty', 'f1xx': 'Wfoxx', 'dP': 'WdP'}
fm = {'X': '{:.4f}', 'Ql': '{:.2f}', 'y_star': '{:.5f}', 'P_nose': '{:.5f}', 'k0': '{:.3f}', 'A': '{:.2f}', 'B': '{:.3f}', 'nu': '{:.4f}', 'g_x': '{:.3f}', 'g_y': '{:.3f}', 'f1y': '{:.1f}', 'f2x': '{:.3f}', 'f2y': '{:.2f}', 'f1xx': '{:.2f}', 'dP': '{:.4f}'}
for k in names: M(names[k], o[k], fm[k])
M('Wdelta', o['delta0'] * 1e5, '{:.3f}'); M('WkHpred', o['kH_pred'] * 1e3, '{:.4f}'); M('WkHpredRaw', o['kH_pred'], '{:.6f}'); M('WkHsim', o['kH'] * 1e3, '{:.4f}'); M('WkhPred', o['kh_pred'] * 1e3, '{:.4f}'); M('Wkhsim', o['kh'] * 1e3, '{:.4f}')
M('WerrH', abs(o['err_kH']) * 100, '{:.3f}'); M('Werrh', abs(o['err_kh']) * 100, '{:.3f}'); M('Wratio', o['ratio'], '{:.5f}'); M('Wwindow', o['window'] * 1e3, '{:.4f}'); M('WerrWin', abs(o['err_window']) * 100, '{:.2f}')
M('WtrJ', o['trJ_hom'] * 1e4, '{:.3f}'); M('WtrJpred', o['trJ_hom_pred'] * 1e4, '{:.3f}'); M('Wdetrm', o['H4_det'], '{:.4f}')
sens = list(o['kh_sensitivity'].values()); M('Wsens', (max(sens) - min(sens)) / abs(o['kh']) * 100, '{:.4f}')
per = o['periods']; M('WTtauA', per[0]['T_tau'], '{:.1f}'); M('WTtauB', per[-1]['T_tau'], '{:.1f}'); M('WTdaeA', per[0]['T_DAE'] * 1e3, '{:.2f}'); M('WTdaeB', per[-1]['T_DAE'] * 1e3, '{:.2f}'); M('WTdaeChange', abs(per[-1]['T_DAE'] / per[0]['T_DAE'] - 1) * 100, '{:.2f}')
w('tab_W.tex', [f"{p['frac']:.2f} & {p['kappa']:.6f} & {p['T_tau']:.2f} & {p['T_DAE']*1e3:.3f}\\\\" for p in per])
devs.append(abs(last[3] / last[4] - 1) * 100); devs.append(abs(fl(sm[-1])[3] / (6 / 7) - 1) * 100)
M('AbsMax', max(devs), '{:.2f}')
import csv as _csv, math as _math
def _sci(v):
    e = int(_math.floor(_math.log10(v))); return '$%.1f\\times10^{%d}$' % (v / 10 ** e, e)
_td = list(_csv.DictReader(open('../results/time_domain_check.csv')))
M('TdRelMax', max(abs(float(r['rel_diff'])) for r in _td) * 100, '{:.4f}')
M('TdRelFine', abs(float(_td[-1]['rel_diff'])) * 100, '{:.5f}')
M('TdClosMax', _sci(max(float(r['closure']) for r in _td)), '{}')
M('TdMinG', _sci(float(_td[-1]['min_abs_g'])), '{}')
w('numbers.tex', mac)
print('tables and numbers written:', len(mac), 'macros')
# the row files are also exposed as macros (\rowsM, \rowsMi, ...): \input inside a tabular is not reliable in LaTeX
import glob, os, re
rows_out = []
for f in sorted(glob.glob(R + 'tab_*.tex')):
    nm = os.path.basename(f)[4:-4]
    if not re.fullmatch(r'[A-Za-z]+', nm): continue
    body = open(f).read().strip().replace('\n', ' ')
    rows_out.append('\\newcommand{\\rows%s}{%s}' % (nm, body))
open(R + 'rows.tex', 'w').write('\n'.join(rows_out) + '\n')
