from tensors import *
if __name__=='__main__':
    for d in [31,39,55,79,103]:
        run(f'A7-d{d}-s32',f'CT-d{d}-paired',50,30)
