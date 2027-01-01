``ncjoin_mpi`` and ``extract_data_join`` count a set as not joined (exit 1) when its joined file fails to close, and ``-d`` then keeps its partial files; they deleted them.
