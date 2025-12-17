import scanpy as sc
import anndata as ad
import bbknn
import pandas as pd


def filter_recluster_bb(adata,fil,copy_and_filter=True,batch_input='4',query_batch_input=True,bbknn_trim=False,lib_col_name='lib'):
    sc.settings.set_figure_params(dpi=150)
    
    # perform the filtering and create a new object
    print('Copying adata to odata with filtering...')
    odata = adata[fil].copy()
        
    print('Screening for libraries with < 5 cells')
    count_series = odata.obs.groupby(by=lib_col_name).count().iloc[:, 0]

    # list of all libraries present
    count_series_all_libs_list = count_series.index.tolist()

    # list of all libraries with at least 5 cells
    list_of_libs_with_min_cells = count_series[count_series >= 5].index.tolist()

    # set math to find the removed libraries
    removed_libraries_list = list(set(count_series_all_libs_list) - set(list_of_libs_with_min_cells))
    print('The following libraries have < 5 cells and were removed from the reclustering: '
          + str(removed_libraries_list))

    print(fil.shape)
    fil = fil & odata.obs[lib_col_name].isin(list_of_libs_with_min_cells)
    print(fil)
    print(fil.shape)

    true_barcodes = fil.index[fil]
    odata = odata[true_barcodes]
        
    # filter genes out that aren't being used
    sc.pp.filter_genes(odata, min_cells=3)

    # detect variable genes in each dataset separately using the batch_key parameter
    sc.pp.highly_variable_genes(
        odata,
        n_top_genes=4000,
        batch_key=lib_col_name
    )
        
    # pca
    sc.tl.pca(odata)
    
    # bbknn
    odata_bb = sc.external.pp.bbknn(odata, batch_key=lib_col_name, copy=True)
        
    # show results
    sc.tl.umap(odata_bb)
    print('Leiden clustering with Res=0.2')
    sc.tl.leiden(odata_bb, resolution=0.2)
    sc.pl.umap(odata_bb, color=['leiden', lib_col_name], title=['BBKNN - leiden', 'BBKNN - lib'])
    
    return odata_bb


def store_doublet_info(adata, cluster, leiden_col, sample_col, doublet_type, file):
    # get the cell barcodes of cells to remove
    cells_to_remove = adata[adata.obs[leiden_col] == cluster].obs_names
    # get the samples of the cells to remove
    samples_of_cells_to_remove = adata[adata.obs[leiden_col] == cluster].obs[sample_col]
    cell_type_being_removed = doublet_type # doublet type

    # open the doublet csv
    with open(file, 'a') as f:
        for i in range(len(cells_to_remove)):
            cell = cells_to_remove[i].strip()
            sample = samples_of_cells_to_remove[i].strip()
            # write information, one cell per line
            f.write(cell + ',' + sample + ',' + cell_type_being_removed + '\n')


def update_annotations(adata, adata_subset, annotation_col, annotation_dict):
    print(f'Updating {annotation_col}...')
    
    # map leiden to cell type labels
    mapped = adata_subset.obs['leiden'].map(annotation_dict)
    
    # get the current categories in overall adata and new ones in subset
    current_cats = adata.obs[annotation_col].cat.categories
    new_cats = mapped.dropna().unique()
    all_cats = current_cats.union(pd.Index(new_cats))
    
    # assign subset as categorical
    adata_subset.obs[annotation_col] = pd.Categorical(mapped, categories=all_cats)
    
    new_annots = adata_subset.obs[annotation_col]
    print(new_annots.head())
    print(f"Categories in subset: {len(new_annots.cat.categories)}")

    # add missing categories to overall adata
    to_add = set(new_annots.cat.categories) - set(current_cats)
    if to_add:
        print(f"Adding {len(to_add)} new categories: {sorted(to_add)}")
        adata.obs[annotation_col] = adata.obs[annotation_col].cat.add_categories(to_add)
    else:
        print("No new categories to add.")

    # update values
    adata.obs.loc[new_annots.index, annotation_col] = new_annots.values

    # plot
    sc.pl.umap(adata_subset, color=annotation_col)
    sc.pl.umap(adata, color=annotation_col)


def remove_cells(adata, anno_col, anno_remove_name):
    # copy cells wanting to keep
    adata = adata[adata.obs[anno_col] != anno_remove_name, :].copy()
    # reset the categories
    adata.obs[anno_col] = adata.obs[anno_col].cat.remove_unused_categories()
    return adata
  
