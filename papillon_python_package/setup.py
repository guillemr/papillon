# The C extension; the rest of the configuration is in pyproject.toml.
from setuptools import Extension, setup

setup(
    ext_modules=[
        Extension(
            "papillon_cpt._core",
            sources=["src/papillon_cpt/_core.c", "csrc/papillon_api.c", "csrc/papillon_generic_c.c", "csrc/aglais_c.c"],
            include_dirs=["csrc"],
        )
    ]
)
