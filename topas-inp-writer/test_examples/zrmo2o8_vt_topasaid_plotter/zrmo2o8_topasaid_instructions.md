# ZrMo2O8 TopasAId plotter example
- This example shows how the topasaid_plotter can be used to display Rietveld fits and show the evolution of refined parameters automatically.
- It's slightly artificial in that you would normally just open one plotter and click between the different display options under "View".  Opening three tabs in this example may slow down the display.
- One tab will show the raw experimental data in 2D mode initially
- One tab will show the Rietveld fits in waterfall mode as they complete
- One tab will plot the refined parameters
- Go to "Display options" or "Multiple pattern" options to change the data plots
- Go to "Plot trends" to change the parameter plots
- If you click on a parameter plot then switch to "Single" view it will show the corresponding Rietveld.
- Click on the Help section for the manual

## General instructions
1. Just work with the topas-inp-writer and associated skills
1. Remove any old "results.txt" in this folder.  Remove any old .riet files from the riet_files folder.

# This example
1. Launch a topasaid_plotter and read in d8_01612.raw and display it as a 2d surface plot. 
1. In a second tab open a topasaid_plotter window that is ready to plot from a file called results.txt in this folder.  Open it so that trends view is displayed.  Show the first 10 plots.
1. In a third tab  open a topasaid_plotter window that reads and displays all Rietveld fits in the subfolder riet_files.  Show a waterfall plot and set the options so that the plot updates as Rietvelds are completed.
1. Once the plottes are open run d8_01612_vt_topasaid_plotter_02.inp through topas. 