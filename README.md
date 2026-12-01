This is an accesible forward gravity model in Python created for the study of
the Kentland anomaly by Aidan Redmond. The three files with names that start
with example_ are demonstrations of model use.

### Filetree:

- **app** (contains module files with custom functions for the model)
  - grav_model.py (lower level, physics-based functions that the rest of the
    model depends on)
  - model_tools.py (higher level GModel class that stores gravity data and
    user-created Xarray layers as properties. Includes methods to create and
    display gravity surfaces, polynomial fits, and error visualizations.
    GModel's initialization method is also where basic data formatting is
    changed if the user is using a different dataset)
- **data** (where GModel expects the data file to be, not included on GitHub)
  - WhereToFindTheData.md (link to the data source)
- example_data_display.py (demonstration of data display formats including
  geographical, polynomial fit, contour plot, and masking)
- example_density.py (demonstration of a density distribution simulation)
- example_iteration.py (demonstration of varying a parameter, simulating
  multiple density distributions, and comparing error)
- example_resolution.py (demonstration of different resolution and area for the same density distrobution)
- README.md (this document)
- requirements.txt (external Python packages required for this model)
