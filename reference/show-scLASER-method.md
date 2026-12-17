# Display a scLASER object

Prints a compact summary listing the dimensions of each populated slot
of a
[scLASER](https://sclaser.readthedocs.io/reference/scLASER-class.md)
object. Empty slots are shown without dimensions.

## Usage

``` r
# S4 method for class 'scLASER'
show(object)
```

## Arguments

- object:

  A [scLASER](https://sclaser.readthedocs.io/reference/scLASER-class.md)
  object.

## Value

Invisibly returns `NULL`; called for its side effect of printing.

## Examples

``` r
obj <- scLASER(metadata = data.frame(cell_type = c("A", "B")))
obj
#> scLASER object
#> ---------------
#> Slots: 
#>   metadata:  2 1 
#>   pcs:  
#>   umap:  
#>   harmony:  
#>   nam_pcs:  
#>   NAM_matrix:  
#>   plsda_LV:  
#>   pipeline_output:  
```
