# Data preprocessing - SocioPatterns school datasets

## Environment

The Python environment for data preprocessing is defined in `requirements.txt` in the root directory of the repository.

[`stu`](https://github.com/kunegis/stu) is used for build automation.

## Data

The raw data is available at [sociopatterns.org](https://sociopatterns.org/) and should be put into the `data/` folder:

```
ls data/

metadata_HS.csv  metadata_PS.csv  tij_HS.dat  tij_PS.dat
```

## Scripts

1. `tij2edges-duration.py`

    This script takes two input files, `f_input_tij` and `f_input_metadata`.

    * `f_input_tij` is a TSV file with format `timestamp  i  j`,
    where `timestamps` are in seconds and have 20s resolution. `i` and `j` are the agent IDs. Each line means agents `i` and `j` are in contact at `timestamp`.
    IDs are not necessarily consecutive.

    * `f_input_metadata` is a CSV file with information of the genders of the agents.

    The script reads the two files and generate the contact duration data with gender information.
    The output file is a CSV file with the following format:

    ```
    i,j,gender_i,gender_j,group_id,tau
    ```

    Each line of the output represents a pairwise contact lasting `tau` timesteps (1 timestep = 20s) between agents `i` and `j`.
    A pairwise contact is defined as a maximal sequence of consecutive timesteps at which agents `i` and `j` are in contact.
    Two agents may have multiple contacts.

    IDs (`i` and `j`) are renumbered consecutively starting from 0, and are ensured such that `i < j` for downstream tasks.

    `gender_i` and `gender_j` are the corresponding genders.

    `group_id` is a unique ID of the pair `(i, j)`.

2. `tij2triangles-duration.py`

    Similar to `tij2edges-duration.py` but instead generates triadic contact duration data with the following format as output:

    ```
    i,j,k,gender_i,gender_j,gender_k,group_id,tau
    ```

3. `tij2tetrahedra-duration.py`

    Similar to `tij2edges-duration.py` but instead generates tetradic contact duration data with the following format as output:

    ```
    i,j,k,l,gender_i,gender_j,gender_k,gender_l,group_id,tau
    ```

## Execution

To perform data preprocessing, use

```
stu
```
