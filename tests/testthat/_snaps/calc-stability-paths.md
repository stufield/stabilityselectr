# `calc_stability_paths()` generates expected matrix for `cox`

    Code
      sum(mat)
    Output
      [1] 19
    Code
      c(table(mat))
    Output
       0  1  2 
      64 13  3 
    Code
      colSums(mat)
    Output
      [1]  0 19
    Code
      rowSums(mat)
    Output
       [1] 0 2 0 0 0 0 1 0 1 0 0 2 1 1 1 0 1 1 0 1 0 0 0 0 1 0 0 1 0 1 0 1 0 0 0 1 2 0
      [39] 0 0

