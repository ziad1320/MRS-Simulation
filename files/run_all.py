import runpy
for step in ("step1_voxel", "step2_suppression", "step3_sequence", "step4_real", "step5_compare"):
    print("=====", step); runpy.run_path(step + ".py", run_name="__main__")
