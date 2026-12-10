# Training-set analysis

Measurements read from the owner's training set of recorded basses, a
collection of free sample libraries kept outside the repository. The
recordings are never committed. Each tool states its measure and usage at
its head, and the source comments that quote a figure name the tool that
reads it.

Run the tools with `python3 -I` (NumPy and soundfile), passing the training
set's folder and a built `RenderBasstra`.

| Tool | Reads |
| --- | --- |
| `dynamics_brightening.py` | how much brighter 800 Hz–2.5 kHz and 2.5–6 kHz grow on 35–300 Hz from a soft layer to a hard one: the Airwindows Rickenbacker (fingers and thumb, neck and bridge pickups; Airwindows Free Studio, CC BY 3.0), MDM's Jazz Bass and Low Fat Bass, against the model's finger and thumb ladders |
