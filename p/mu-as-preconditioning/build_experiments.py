"""Reproduce numerical trajectories and standalone interactive figures."""
from pathlib import Path
import json
import numpy as np
import plotly.graph_objects as go

OUT = Path(__file__).resolve().parent
records = {}


def figure(name, datasets, parameter, ylabel):
    fig = go.Figure()
    steps = []
    colors = ['#2563eb', '#e76f51', '#159570']
    count = len(datasets[0][1])
    for index, (value, curves) in enumerate(datasets):
        for j, (label, values) in enumerate(curves):
            fig.add_trace(go.Scatter(y=values, name=label, visible=index == 0,
                                    line=dict(color=colors[j], dash='dash' if j == 2 else 'solid')))
        visible = [False] * (len(datasets) * count)
        visible[index * count:(index + 1) * count] = [True] * count
        steps.append(dict(method='update', args=[{'visible': visible}], label=str(value)))
    fig.update_layout(template='plotly_white', height=520,
                      margin=dict(l=70, r=25, t=25, b=100),
                      xaxis_title='Iteration', yaxis_title=ylabel,
                      yaxis_type='log', legend=dict(orientation='h', y=1.12),
                      sliders=[dict(active=0, currentvalue=dict(prefix=parameter + ' = '), steps=steps)])
    fig.write_html(OUT / (name + '.html'), include_plotlyjs=True,
                   config=dict(responsive=True, displaylogo=False))
    records[name] = [{'parameter': value, 'curves': {label: np.asarray(y).tolist() for label, y in curves}}
                     for value, curves in datasets]


# Fixed block under an exact coordinate reparameterization z=S w.
base = np.array([[1., .3], [.3, 1.]])
target = np.ones(2)
initial = np.array([.4, 1.6])
scaling = []
for scale in [1, 3, 10, 30, 100]:
    inverse = np.diag([1 / scale, 1.])
    curvature = inverse @ base @ inverse
    linear = inverse @ base @ target
    mu = np.array([scale, 1.]) * initial
    gd = mu.copy()
    eta = 1 / np.linalg.eigvalsh(curvature)[-1]
    mu_error, gd_error = [], []
    for _ in range(201):
        mu_error.append(float(np.linalg.norm(inverse @ mu - target)))
        gd_error.append(float(np.linalg.norm(inverse @ gd - target)))
        mu *= linear / (curvature @ mu)
        gd -= eta * (curvature @ gd - linear)
    scaling.append((scale, [('MU', mu_error), ('GD, step 1 / largest eigenvalue', gd_error)]))
for _, curves in scaling:
    assert np.allclose(curves[0][1], scaling[0][1][0][1], atol=1e-13)
figure('coordinate-scaling', scaling, 'Coordinate scale', 'Error in original coordinates')

correlations = []
for c in [0, .3, .6, .9, .99]:
    curvature = np.array([[1., c], [c, 1.]])
    w = np.array([1.001, .999])
    errors = []
    for _ in range(301):
        errors.append(float(np.linalg.norm(w - 1)))
        w *= (curvature @ target) / (curvature @ w)
    rate = 2 * c / (1 + c)
    prediction = errors[0] * rate ** np.arange(301)
    active = [(errors[i + 1] / errors[i]) for i in range(10, 50) if errors[i] > 1e-10]
    if active:
        assert abs(np.median(active) - rate) < 1e-5
    gram = np.array([1.001, .999])
    gram_errors = []
    for _ in range(301):
        gram_errors.append(float(np.linalg.norm(gram - target)))
        gram -= np.linalg.solve(curvature, curvature @ gram - curvature @ target)
    assert gram_errors[1] < 1e-12
    correlations.append((c, [('MU diagonal metric', errors), ('Gram metric, fixed block', gram_errors), ('MU spectral prediction', prediction)]))
figure('component-correlation', correlations, 'Correlation c', 'Distance to block optimum')

joint = []
for epsilon in [.1, .03, .01, .003, .001]:
    data = np.array([[1., epsilon], [epsilon, 1.]])
    leading = np.array([1., 1.]) / np.sqrt(2)
    trailing = np.array([1., -1.]) / np.sqrt(2)
    h = leading + .2 * trailing
    errors = []
    for _ in range(2501):
        errors.append(float(abs(trailing @ h / (leading @ h))))
        w = data @ h / (h @ h)
        h = data.T @ w / (w @ w)
    rate = ((1 - epsilon) / (1 + epsilon)) ** 2
    predicted = .2 * rate ** np.arange(2501)
    assert np.max(np.abs(np.array(errors) - predicted)) < 1e-12
    joint.append((epsilon, [('Measured alternating MU', errors), ('Exact spectral prediction', predicted)]))
figure('joint-coupling', joint, 'Residual gap parameter epsilon', 'Directional error |b / a|')

boundary = []
for slack in [0, .05, .2, .5]:
    curvature = np.array([[1., .5], [.5, 1.]])
    linear = np.array([1., .5 * (1 - slack)])
    w = np.array([.95, .1])
    values = []
    for _ in range(1001):
        values.append(float(w[1]))
        w *= linear / (curvature @ w)
    boundary.append((slack, [('Measured second coordinate', values)]))
figure('boundary', boundary, 'Complementarity parameter', 'Second coefficient')

(OUT / 'experiment-data.json').write_text(json.dumps(records), encoding='utf-8')
print('Four experiments generated. Scaling invariance and spectral predictions verified.')

