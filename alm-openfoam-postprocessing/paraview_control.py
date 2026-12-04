# paraview_control.py - minimal ParaView (pvpython) snippet: save a screenshot of the active render view.
# Run inside ParaView's Python shell or with pvpython after a state/pipeline has been loaded.
# NOTE: '/path/to/image.png' is a placeholder output path; edit before use. Not used by any paper figure
# script directly; kept as a template for scripted ParaView exports (see also save_csv_flowfield.py).
import paraview.simple as pv

# Get the active view
render_view = pv.GetActiveViewOrCreate('RenderView')  # existing render view, or a new one if none is open

# Save the screenshot
pv.SaveScreenshot('/path/to/image.png', render_view)