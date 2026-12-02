# Troubleshooting

## Problems install `ensembl-vep`

### Using `pip`

If, after installing with `pip`, `vep --help` produces an error message like this `vep: command not found`, you will need to add the directory containing the `vep` command to your $PATH variable. To find where the `ensembl-vep` package is installed, run:
```bash
pip show ensembl-vep
```
The `Location:` line in the output shows where the `ensembl-vep` package is installed. 

To find out where the `vep` command is located, run:
```bash
pip show -f ensembl-vep | grep '/vep$'
```

This shows where the `vep` command is located and is relative to the `ensembl-vep` package directory above. For the `vep` command to run, the directory containing `vep` must added to the PATH variable.
```bash
PATH=$PATH:<PACKAGE_DIR>/<BIN_DIR>
```
This will only work for the current terminal session. To make the change permenant, add `PATH=$PATH:<PACKAGE_DIR>/<BIN_DIR>` to the appropriate `.zshrc`/`.bashrc` file.
