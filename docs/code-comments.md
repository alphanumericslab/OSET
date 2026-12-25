# Comments and help text in OSET code

OSET functions are read by engineers and researchers in biomedical signal processing. Each function should read as a
method someone can follow and check, not as a block of code.

## Help text (docstring / MATLAB help block)

- First line: what the function computes, in one sentence.
- Then the method, in a few sentences: the signal model or the idea, and why it is done this way. Cite the source
  (paper, standard, guideline) when there is one.
- Then the inputs and outputs, with units and conventions (sample indices 0-based in Python, 1-based in MATLAB; NaN or
  None for missing).
- No project history. Round numbers, issue ids, "the lead said" and similar notes go in the Revision History or the
  commit message, not in the description of the method.

## Comments in the body

This applies to every OSET function, in both languages. There is no fixed density. Comment the **steps of the
method** and the **non-obvious decisions**, usually once per logical block. A reader skimming only the comments should
be able to follow the algorithm.

A single line sometimes needs its own justification, for example a guard against division by zero, an index offset,
a clipped range or a constant. Give it a very short end-of-line comment:

```python
k = max(1, round(0.05 * fs))  # at least one sample at low fs
```

Comment:

- the purpose of each stage (e.g. "Baseline: least-squares line on the isoelectric segment beside the wave");
- the reason behind a choice that is not evident: a threshold, a tolerance, a fallback, a sign flip, an order of operations;
- the physiology or signal property relied on (e.g. "for a Gaussian wave the tangent at the inflection point meets the baseline two widths from the centre");
- the units and the index base where they change;
- edge cases and why the function returns what it returns there.

Do not comment:

- what a line evidently does (`# compute the mean`, `% loop over leads`);
- the language or library (`# convert to numpy array`);
- history ("changed in R98", "was 3 before"). That goes in the revision history.

Use plain comments (`#` in Python, `%` in MATLAB). Put a step comment on the line before the step it describes, and
keep end-of-line comments for one-line justifications. Avoid
banner lines (`% ----`, `# ====`) and `%%` cell markers inside functions.

Keep comments short, in full sentences or clear fragments. Write them in present tense, and update them with the code.
The MATLAB port carries the same comments at the same steps as its Python reference, so the two read alike.

## Example

Before:

```python
x = np.asarray(x, dtype=float) * (1.0 if pol >= 0 else -1.0)
...
d = np.gradient(src)
seg = d[lo:hi + 1]
i = lo + int(np.nanargmin(seg) if side == "right" else np.nanargmax(seg))
slope = d[i]
if slope == 0 or (side == "right" and slope > 0) or (side == "left" and slope < 0):
    return None
t_cross = (c - x[i] + slope * i) / (slope - m)
```

After:

```python
# Work on an upright wave: flip negative waves so the onset rises and the end falls.
x = np.asarray(x, dtype=float) * (1.0 if pol >= 0 else -1.0)
...
# Steepest point of the slope on this side: maximal descent after the peak (end) or maximal ascent before it (onset).
# The smooth model is used when given; the derivative of the recorded beat is noisy and overestimates the slope.
d = np.gradient(src)
seg = d[lo:hi + 1]
i = lo + int(np.nanargmin(seg) if side == "right" else np.nanargmax(seg))
slope = d[i]
# A flat or wrong-signed slope means no wave edge in the range.
if slope == 0 or (side == "right" and slope > 0) or (side == "left" and slope < 0):
    return None
# The boundary is where the tangent x[i] + slope (t - i) meets the baseline m t + c.
t_cross = (c - x[i] + slope * i) / (slope - m)
```
