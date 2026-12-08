# Set up a family project

From the repository root, create and activate the environment used in the
workflow guides.

```bash
conda env create -f environment/environment.yml
conda activate funczymedb
```

[environment.yml](environment.yml) lists the tools for building the database,
screening family members and running both prediction methods. The sequence
model used by FuncPred-AI loads its weights on first use. The examples run
on CPU. A CUDA-enabled installation can also use a GPU.

In [instance.yaml](instance.yaml), replace the placeholders with your family
name, description, membership rule and reference. Add the maintainers and
update the paths if your project uses a different layout. This file describes
the project for readers. Pass the corresponding paths explicitly when you
run the scripts.

If you publish a Code Ocean capsule, keep its image definition and installation
steps in this directory.
