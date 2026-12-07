"""
GemmaEngine - Ollama API wrapper for clinical genomics LLM integration.
Supports streaming, caching, model routing (12B=speed, 27B=quality).
"""

import json
import hashlib
import threading
from collections import OrderedDict
from urllib.request import Request, urlopen
from urllib.error import URLError

OLLAMA_URL = "http://localhost:11434"
MODEL_FAST = "gemma3:12b"
MODEL_QUALITY = "gemma3:27b"


class LRUCache:
    """Simple thread-safe LRU cache."""

    def __init__(self, maxsize=512):
        self._cache: OrderedDict[str, str] = OrderedDict()
        self._maxsize = maxsize
        self._lock = threading.Lock()

    def get(self, key: str) -> str | None:
        with self._lock:
            if key in self._cache:
                self._cache.move_to_end(key)
                return self._cache[key]
        return None

    def put(self, key: str, value: str):
        with self._lock:
            if key in self._cache:
                self._cache.move_to_end(key)
            self._cache[key] = value
            if len(self._cache) > self._maxsize:
                self._cache.popitem(last=False)


class GemmaEngine:
    """Thread-safe Ollama API client with clinical genomics optimizations."""

    def __init__(self, base_url: str = OLLAMA_URL):
        self.base_url = base_url
        self._cache = LRUCache(512)
        self._cancel = threading.Event()

    # ------------------------------------------------------------------
    # Low-level API
    # ------------------------------------------------------------------

    def generate(
        self,
        prompt: str,
        model: str = MODEL_FAST,
        system: str = "",
        temperature: float = 0.3,
        max_tokens: int = 2048,
    ) -> str:
        """Synchronous generation (blocks until complete)."""
        body = {
            "model": model,
            "prompt": prompt,
            "stream": False,
            "options": {"temperature": temperature, "num_predict": max_tokens},
        }
        if system:
            body["system"] = system
        data = json.dumps(body).encode()
        req = Request(
            f"{self.base_url}/api/generate",
            data=data,
            headers={"Content-Type": "application/json"},
        )
        with urlopen(req, timeout=300) as resp:
            result = json.loads(resp.read())
        return result.get("response", "")

    def chat(
        self,
        messages: list[dict],
        model: str = MODEL_FAST,
        system: str = "",
        temperature: float = 0.3,
        max_tokens: int = 4096,
    ) -> str:
        """Synchronous chat completion."""
        msgs = []
        if system:
            msgs.append({"role": "system", "content": system})
        msgs.extend(messages)
        body = {
            "model": model,
            "messages": msgs,
            "stream": False,
            "options": {"temperature": temperature, "num_predict": max_tokens},
        }
        data = json.dumps(body).encode()
        req = Request(
            f"{self.base_url}/api/chat",
            data=data,
            headers={"Content-Type": "application/json"},
        )
        with urlopen(req, timeout=300) as resp:
            result = json.loads(resp.read())
        return result.get("message", {}).get("content", "")

    def generate_stream(
        self,
        prompt: str,
        model: str = MODEL_FAST,
        system: str = "",
        temperature: float = 0.3,
        max_tokens: int = 4096,
        callback=None,
    ) -> str:
        """Streaming generation. callback(token: str) called per chunk."""
        self._cancel.clear()
        body = {
            "model": model,
            "prompt": prompt,
            "stream": True,
            "options": {"temperature": temperature, "num_predict": max_tokens},
        }
        if system:
            body["system"] = system
        data = json.dumps(body).encode()
        req = Request(
            f"{self.base_url}/api/generate",
            data=data,
            headers={"Content-Type": "application/json"},
        )
        full = []
        with urlopen(req, timeout=300) as resp:
            for line in resp:
                if self._cancel.is_set():
                    break
                try:
                    chunk = json.loads(line)
                except json.JSONDecodeError:
                    continue
                token = chunk.get("response", "")
                if token:
                    full.append(token)
                    if callback:
                        callback(token)
        return "".join(full)

    def chat_stream(
        self,
        messages: list[dict],
        model: str = MODEL_FAST,
        system: str = "",
        temperature: float = 0.3,
        max_tokens: int = 4096,
        callback=None,
    ) -> str:
        """Streaming chat. callback(token: str) called per chunk."""
        self._cancel.clear()
        msgs = []
        if system:
            msgs.append({"role": "system", "content": system})
        msgs.extend(messages)
        body = {
            "model": model,
            "messages": msgs,
            "stream": True,
            "options": {"temperature": temperature, "num_predict": max_tokens},
        }
        data = json.dumps(body).encode()
        req = Request(
            f"{self.base_url}/api/chat",
            data=data,
            headers={"Content-Type": "application/json"},
        )
        full = []
        with urlopen(req, timeout=300) as resp:
            for line in resp:
                if self._cancel.is_set():
                    break
                try:
                    chunk = json.loads(line)
                except json.JSONDecodeError:
                    continue
                token = chunk.get("message", {}).get("content", "")
                if token:
                    full.append(token)
                    if callback:
                        callback(token)
        return "".join(full)

    def cancel(self):
        self._cancel.set()

    # ------------------------------------------------------------------
    # High-level cached helpers
    # ------------------------------------------------------------------

    def _cache_key(self, prefix: str, text: str) -> str:
        h = hashlib.md5(text.encode()).hexdigest()[:12]
        return f"{prefix}:{h}"

    def translate(self, text: str, target: str = "日本語") -> str:
        """Cached translation using fast model."""
        if not text or not text.strip():
            return ""
        key = self._cache_key("tr", text)
        cached = self._cache.get(key)
        if cached:
            return cached
        prompt = (
            f"Translate the following text to {target}. "
            f"Output ONLY the translation, no explanation.\n\n{text}"
        )
        result = self.generate(prompt, model=MODEL_FAST, temperature=0.1, max_tokens=1024)
        result = result.strip()
        self._cache.put(key, result)
        return result

    def explain_term(self, term: str, context: str = "") -> str:
        """Cached term explanation using fast model."""
        key = self._cache_key("ex", f"{term}|{context}")
        cached = self._cache.get(key)
        if cached:
            return cached
        ctx = f" (Context: {context})" if context else ""
        prompt = (
            f"臨床遺伝学の専門用語を日本語で簡潔に説明してください。\n"
            f"用語: {term}{ctx}\n\n"
            f"1-3文で、臨床的意義を含めて説明してください。"
        )
        result = self.generate(prompt, model=MODEL_FAST, temperature=0.2, max_tokens=512)
        result = result.strip()
        self._cache.put(key, result)
        return result

    def list_models(self) -> list[str]:
        """List available Ollama models."""
        try:
            req = Request(f"{self.base_url}/api/tags")
            with urlopen(req, timeout=5) as resp:
                data = json.loads(resp.read())
            return [m.get("name", "") for m in data.get("models", [])]
        except Exception:
            return []

    def is_available(self) -> bool:
        try:
            req = Request(f"{self.base_url}/api/tags")
            with urlopen(req, timeout=3) as resp:
                resp.read()
            return True
        except Exception:
            return False
