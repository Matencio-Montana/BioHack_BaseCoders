"""Pick the best available torch device: NVIDIA CUDA, then Apple MPS, then CPU."""

import torch


def get_device() -> torch.device:
    if torch.cuda.is_available():
        return torch.device("cuda")
    if getattr(torch.backends, "mps", None) and torch.backends.mps.is_available():
        return torch.device("mps")
    return torch.device("cpu")


if __name__ == "__main__":
    d = get_device()
    print(f"torch {torch.__version__} -> {d}")
    if d.type == "cuda":
        print(torch.cuda.get_device_name(0))
