# D1 — DC2 versus DCWH (Fig. 3)

Source: `WienerHammersteinVersion/WHtype_LTI`. `implementation/demo.m` is the unmodified development driver (5 dB, WH-DC only). `implementation/run_paper_D1.m` is an adapted copy selecting both `DC2-DC` and `WH-DC`, 20 dB, and `Databank/FilteredMultisineInput_L2`. Run it from `implementation` after extracting D1 data. This selects the second-order input-filter variant consistent with the current generator; exact published realization remains unconfirmed. `FilteredMultisineInput_L30` is another 20 dB candidate retained for comparison. Root Databank is 5 dB and must not be mistaken for paper data.

80 repetitions; N=400; n=80; M=2. Test data follows the training segment. Kernel aliases: DC2-DC = DC2; WH-DC = DCWH. Adapted driver has not been numerically executed.
