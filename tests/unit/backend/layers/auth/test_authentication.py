import base64
import json
import os
import time
import unittest
from unittest.mock import patch
from urllib.parse import parse_qs, urlparse

import requests
from flask import Flask, g
from joserfc import jwt
from joserfc.jwk import RSAKey

from backend.common.corpora_config import CorporaAuthConfig
from backend.common.server.request_id import generate_request_id
from backend.common.utils.http_exceptions import UnauthorizedError
from backend.portal.api.app.v1 import authentication

API_BASE_URL = "https://auth.example.com"
CLIENT_ID = "test_client_id"
COOKIE_NAME = "cxguser"
FRONTEND_URL = "https://frontend.example.com"
METADATA_URL = f"{API_BASE_URL}/.well-known/openid-configuration"
JWKS_URL = f"{API_BASE_URL}/.well-known/jwks.json"
TOKEN_URL = f"{API_BASE_URL}/oauth/token"
ISSUER = f"{API_BASE_URL}/"


class TestOAuthFlow(unittest.TestCase):
    """Exercise login -> callback -> logout against a mocked OIDC provider."""

    def setUp(self):
        self.env = patch.dict(os.environ, {"DEPLOYMENT_STAGE": "test"})
        self.env.start()
        for var in ("FRONTEND_URL", "API_URL"):
            os.environ.pop(var, None)

        self.auth_config = CorporaAuthConfig()
        self.auth_config.set(
            dict(
                api_base_url=API_BASE_URL,
                auth0_domain="auth.example.com",
                client_id=CLIENT_ID,
                client_secret="test_client_secret",
                api_audience="test_audience",
                cookie_name=COOKIE_NAME,
                callback_base_url="https://backend.example.com",
                redirect_to_frontend=FRONTEND_URL,
            )
        )

        self.provider_key = RSAKey.generate_key(2048, parameters={"kid": "provider-key"})
        self.signing_key = self.provider_key
        self.token_requests = []

        self.app = Flask(__name__)
        self.app.config.update(SECRET_KEY="test-secret", TESTING=True)
        # Mirror the real app: its logging config installs a RequestIdFilter that reads g.request_id.
        self.app.before_request(lambda: setattr(g, "request_id", generate_request_id()))
        self.app.add_url_rule("/login", view_func=authentication.login)
        self.app.add_url_rule("/callback", view_func=authentication.oauth2_callback)
        self.app.add_url_rule("/logout", view_func=authentication.logout)
        self.client = self.app.test_client()

        self.send_patch = patch.object(requests.Session, "send", autospec=True, side_effect=self._fake_send)
        self.send_patch.start()

    def tearDown(self):
        self.send_patch.stop()
        self.auth_config.reset()
        self.env.stop()
        authentication.oauth_client = None

    # --- mocked provider -----------------------------------------------------------------------------------------

    def _json_response(self, request, body):
        response = requests.Response()
        response.status_code = 200
        response.headers["Content-Type"] = "application/json"
        response._content = json.dumps(body).encode()
        response.url = request.url
        response.request = request
        return response

    def _fake_send(self, _session, request, **_kwargs):
        if request.url == METADATA_URL:
            return self._json_response(
                request,
                {
                    "issuer": ISSUER,
                    "jwks_uri": JWKS_URL,
                    "authorization_endpoint": f"{API_BASE_URL}/authorize",
                    "token_endpoint": TOKEN_URL,
                    "id_token_signing_alg_values_supported": ["RS256"],
                },
            )
        if request.url == JWKS_URL:
            return self._json_response(request, {"keys": [self.provider_key.as_dict(private=False)]})
        if request.url == TOKEN_URL:
            self.token_requests.append(parse_qs(request.body))
            return self._json_response(
                request,
                {
                    "access_token": "test_access_token",
                    "refresh_token": "test_refresh_token",
                    "id_token": self._id_token(),
                    "token_type": "Bearer",
                    "expires_in": 3600,
                },
            )
        raise AssertionError(f"Unexpected outbound request: {request.method} {request.url}")

    def _id_token(self):
        now = int(time.time())
        claims = {
            "iss": ISSUER,
            "sub": "test_user_id",
            "aud": CLIENT_ID,
            "iat": now,
            "exp": now + 3600,
            "nonce": self.nonce,
            "email": "fake_user@email.com",
        }
        header = {"alg": "RS256", "kid": "provider-key"}
        return jwt.encode(header, claims, self.signing_key)

    # --- helpers -------------------------------------------------------------------------------------------------

    def _login(self):
        response = self.client.get("/login?redirect=/collections")
        self.assertEqual(response.status_code, 302)
        location = urlparse(response.headers["Location"])
        self.assertEqual(f"{location.scheme}://{location.netloc}{location.path}", f"{API_BASE_URL}/authorize")
        query = parse_qs(location.query)
        self.assertEqual(query["client_id"], [CLIENT_ID])
        self.assertEqual(query["audience"], ["test_audience"])
        self.assertEqual(query["redirect_uri"], ["https://backend.example.com/dp/v1/oauth2/callback"])
        self.assertIn("openid", query["scope"][0].split())
        self.nonce = query["nonce"][0]
        return query["state"][0]

    def _auth_cookie(self, response):
        for header in response.headers.getlist("Set-Cookie"):
            if header.startswith(f"{COOKIE_NAME}="):
                return header.split(";", 1)[0].split("=", 1)[1]
        return None

    # --- tests ---------------------------------------------------------------------------------------------------

    def test_login_and_callback_sets_token_cookie(self):
        state = self._login()

        response = self.client.get(f"/callback?code=test_code&state={state}")

        self.assertEqual(response.status_code, 302)
        self.assertEqual(response.headers["Location"], f"{FRONTEND_URL}/collections")
        self.assertEqual(self.token_requests[0]["code"], ["test_code"])

        cookie = self._auth_cookie(response)
        self.assertIsNotNone(cookie)
        token = json.loads(base64.b64decode(cookie.strip('"')))
        self.assertEqual(token["access_token"], "test_access_token")
        self.assertEqual(token["refresh_token"], "test_refresh_token")
        self.assertIn("id_token", token)
        # authlib's decoded id_token claims must not bloat the cookie
        self.assertNotIn("userinfo", token)

    def test_callback_rejects_id_token_not_signed_by_provider(self):
        state = self._login()
        self.signing_key = RSAKey.generate_key(2048, parameters={"kid": "provider-key"})

        with self.assertRaises(UnauthorizedError):
            self.client.get(f"/callback?code=test_code&state={state}")

    def test_callback_rejects_unknown_state(self):
        self._login()

        with self.assertRaises(UnauthorizedError):
            self.client.get("/callback?code=test_code&state=not-the-issued-state")
        self.assertEqual(self.token_requests, [])

    def test_logout_redirects_to_provider(self):
        response = self.client.get("/logout")

        self.assertEqual(response.status_code, 302)
        location = urlparse(response.headers["Location"])
        self.assertEqual(f"{location.scheme}://{location.netloc}{location.path}", f"{API_BASE_URL}/v2/logout")
        self.assertEqual(parse_qs(location.query), {"returnTo": [FRONTEND_URL], "client_id": [CLIENT_ID]})
