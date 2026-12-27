Fix sparse data type promotion in {func}`~anndata.experimental.concat_on_disk` to prevent value truncation and HDF5 conversion errors, including when missing-value fills change the data type.
