"""pytest 全局配置：固定随机种子，保证骨架阶段结果可复现。"""

from __future__ import annotations

import random

import pytest


@pytest.fixture(autouse=True)
def fixed_random_seed() -> None:
    """每个测试用例运行前重置随机种子。"""
    random.seed(0)
