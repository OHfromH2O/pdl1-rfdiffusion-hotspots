"""scripts/ 를 import 경로에 올립니다.

scripts/ 는 패키지가 아니라 실행 스크립트 모음입니다. 패키지로 만들면
`python scripts/h2_hotspot_contacts.py ...` 처럼 바로 돌리는 지금의
사용법이 깨지므로, 테스트 쪽에서만 경로를 붙입니다.
"""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
